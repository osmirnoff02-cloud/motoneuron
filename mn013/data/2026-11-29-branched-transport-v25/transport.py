"""[codex] 2026-11-28. Conservative G7 transport stage, NOT local HH chemistry.

The legacy process slots own the mean of K rings, not an extra compartment.
K-1 signed contrasts per field reconstruct K rings with an exact weighted mean.
The host owns all net reaction rates. Adenylate conversions follow available donors
in each ring. Other shared reaction rates remain uniform per capacity.
This opt-in approximation is distinct from Claude's standalone local HH tree.
"""
from dataclasses import dataclass, replace
from pathlib import Path
from copy import deepcopy
import hashlib, json, math, importlib.util, sys, ast, csv
from types import SimpleNamespace
import numpy as np

from numba import njit

VERSION='G7-transport-donor-electrodiffusion-2.7'
LEDGER_RTOL=1e-8  # technical flow-scaled acceptance tolerance
LEDGER_POOL_RTOL=2e-12  # provisional roundoff allowance; real-solver V0 still required
LEDGER_COUNTER_EPS_FACTOR=8.  # representation/subtraction allowance for stored ledgers
LEDGER_POLICY='flow_plus_pool_roundoff_v1'  # numerical policy, not biological calibration
CLOSURE='shared_reactions_adenylate_donor_weighted'
FIELDS=('voltage_mV','Ca_delta_uM','ATP_uM','ADP_uM','AMP_uM','Na_i_uM','K_i_uM')
SOMA=(185,0,120,121,122,199,200)
PROCESS=(192,134,136,137,138,219,220)
CONVERSION=1e6/96485.33212*1000.  # identical to the existing host, not a new fit
ROOT=Path(__file__).resolve().parents[2]

def digest(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True,allow_nan=False).encode()).hexdigest()

def source_node(text,selector):
    parts=selector.split('/assign/')
    function=next(n for n in ast.parse(text).body if isinstance(n,ast.FunctionDef) and n.name==parts[0])
    if len(parts)==1:return function
    matches=[n for n in function.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id==parts[1] for t in n.targets)]
    if len(matches)!=1:raise ValueError('Unique host coefficient assignment required: '+selector)
    return matches[0]

def verify_legacy_sources(source_overrides=None):
    """Pin EXECUTED driver kernel and coefficient/context assignments. Overrides are for negative tests only."""
    pins=json.loads(Path(__file__).with_name('legacy_sources.json').read_text(encoding='utf-8'))
    texts={}
    for key,expected in pins.items():
        rel,selector=key.split('::')
        if rel not in texts:texts[rel]=(source_overrides or {}).get(rel) if rel in (source_overrides or {}) else (ROOT/rel).read_text(encoding='utf-8')
        node=source_node(texts[rel],selector)
        actual=hashlib.sha256(ast.dump(node,include_attributes=False).encode()).hexdigest()
        if actual!=expected:raise ValueError('Executed host exchange changed; repeat independent cancellation check: '+key)
    return pins

def load_traffic_path(path,chain,*,expected_sha256):
    """Use a pinned existing morphology measurement, never cylinder branch sum."""
    p=Path(path); raw=p.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=expected_sha256:raise ValueError('Morphometry SHA-256 differs')
    cell=Path(chain['contract']['source']).name.split('.')[0]
    rows=[r for r in csv.DictReader(raw.decode('utf-8-sig').splitlines()) if r['neuron_name']==cell]
    if len(rows)!=1:raise ValueError('Morphometry cell must match uniquely')
    rec=dict(policy='morphology_max_path',distance_um=float(rows[0]['max_path_um']),cell=cell,
             source=str(p.resolve()),source_sha256=expected_sha256,swc_sha256=chain['passport']['swc_sha256'],
             meaning='Maximum source-trace root-to-tip path, not distance from clipped soma surface; upper aggregate proxy. In three Ziller cells the excess was 10-13 um; Leroy unassessed.')
    validate_traffic_path(chain,rec); return rec

def validate_traffic_path(chain,path):
    if (path.get('policy')!='morphology_max_path' or not np.isfinite(path.get('distance_um',np.nan))
        or path['distance_um']<=0 or path.get('cell')!=Path(chain['contract']['source']).name.split('.')[0]
        or path.get('swc_sha256')!=chain['passport']['swc_sha256'] or len(path.get('source_sha256',''))!=64
        or not path.get('source')):raise ValueError('Explicit matching morphology traffic path required')

def traffic_geometry(geometry,options):
    """Only traffic consumers get the measured path; A/V and cable stay intact."""
    options.record()
    return SimpleNamespace(process_length_um=options.traffic_path['distance_um'],validate=geometry.validate)

def fresh_host_inputs(inputs,chain,*,electrical_policy,chemical_cross_section,traffic_path,provenance):
    """Construct a NEW conditional reference, never migrate an old resting state.

    HH densities/kinetics/reversals unchanged. C=A/100; Rin inversely scales so
    C*Rin, leak density and resting voltage stay fixed. Derived holding current
    scales with C. All absolute drives/conductances/pump counts remain supplied
    totals (AMPA, VGCC, SK, KCNQ, NMDA, injected pA); no blanket rescaling.
    """
    if electrical_policy!='density_HH_fixed_total_drives':raise ValueError('Explicit electrical scaling policy required')
    if inputs.get('checkpoint') is not None or 'branched_transport_parameters' in inputs:
        raise ValueError('Fresh reference builder cannot convert a checkpoint or rescale a prepared package')
    out=deepcopy(inputs); g=geometry_from_chain(chain,out['geometry'])
    c=np.asarray(out['profile_c'],float).copy(); p=np.asarray(out['profile_p'],float)
    if c.ndim!=1 or len(c)<6 or not np.isfinite(c).all() or min(c[:2])<=0 or not np.isfinite(p).all():
        raise ValueError('Valid full electrical profile required')
    old=c.copy(); c[0]=(g.soma_area_um2+g.process_area_um2)/100.;c[1]=old[1]*old[0]/c[0]
    ep=out['editing_parameters']; out['editing_parameters']=replace(ep,volume_um3=g.soma_volume_um3)
    out.update(geometry=g,profile_c=c)
    water=out.get('water_volume_parameters')
    if water is not None:
        out['water_volume_parameters']=replace(water,soma_water_to_reference_ratio=1.,process_water_fraction=g.process_accessible_fraction,
            provenance=water.provenance+'; explicit new G7 reference: water equals accessible chain volume')
    fb=out.get('connected_parameters')
    ref=dict(policy=electrical_policy,profile_c=c.tolist(),original_profile_c=old.tolist(),
             profile_p_sha256=digest(p.tolist()),capacitance_scale=float(c[0]/old[0]),
             AMPA_g_reference_nS=float(ep.g_reference_nS),VGCC_nS=float(fb.g_vgcc_nS if fb else 0.),SK_nS=float(fb.g_sk_nS if fb else 0.),
             unchanged='All HH densities, gates, reversals; absolute AMPA/VGCC/SK/KCNQ/NMDA conductances, injected pA, pump totals and other supplied parameters.',
             changed='C=A/100, Rin inverse area, derived holding current proportional to area; new accessible volumes and matched water. Fresh concentrations, not preserved historical amounts.',
             provenance=provenance)
    opts=BranchedTransportParameters(chain,CLOSURE,'equivalent',provenance,chemical_cross_section,deepcopy(traffic_path),ref)
    opts.record(); out['branched_transport_parameters']=opts
    return out

def validate_host_reference(options,geometry,profile_p,profile_c,editing,feedback):
    rec=options.record()['electrical_reference']
    if not np.array_equal(profile_c,rec['profile_c']) or digest(np.asarray(profile_p).tolist())!=rec['profile_p_sha256']:
        raise ValueError('Electrical reference changed after preparation')
    if not np.isclose(sum([geometry.soma_area_um2,geometry.process_area_um2]),profile_c[0]*100,rtol=1e-12,atol=0):
        raise ValueError('Electrical reference capacitance/area mismatch')
    if (editing.volume_um3!=geometry.soma_volume_um3 or editing.g_reference_nS!=rec['AMPA_g_reference_nS']
        or feedback.g_vgcc_nS!=rec['VGCC_nS'] or feedback.g_sk_nS!=rec['SK_nS']):
        raise ValueError('Changed reference volume or absolute conductance; build new explicit inputs')

def current_protocol(inputs,*,mode):
    """Explicit paired current protocols; never rescale synapses or pumps here."""
    if mode not in ('absolute_pA','preserve_pA_per_pF'):raise ValueError('Explicit current protocol mode required')
    out=deepcopy(inputs);options=out['branched_transport_parameters'];ref=deepcopy(options.electrical_reference)
    if 'injection_protocol' in ref:raise ValueError('Current protocol already prepared')
    schedule=np.asarray(out.get('electrical_schedule'),float)
    if schedule.ndim!=2 or schedule.shape[1]!=4 or not len(schedule) or not np.isfinite(schedule).all() or np.any(schedule[:,1]<=schedule[:,0]):
        raise ValueError('Explicit finite [start,end,soma_pA,process_pA] schedule required')
    factor=1. if mode=='absolute_pA' else float(ref['capacitance_scale'])
    if not np.isfinite(factor) or factor<=0:raise ValueError('Positive capacitance scale required')
    scaled=schedule.copy();scaled[:,2:]*=factor
    ref['injection_protocol']=dict(mode=mode,factor=factor,input_schedule=schedule.tolist(),output_schedule_sha256=digest(scaled.tolist()),
        scope='Only injected pA scaled. Absolute AMPA/VGCC/SK/KCNQ/NMDA and pump totals unchanged. Local HH absent; no direct G3-G6 spike-count comparison.')
    out['branched_transport_parameters']=replace(options,electrical_reference=ref);out['electrical_schedule']=scaled
    return out

def validate_current_protocol(options,schedule):
    rec=options.electrical_reference.get('injection_protocol')
    if not isinstance(rec,dict) or rec.get('mode') not in ('absolute_pA','preserve_pA_per_pF'):
        raise ValueError('Explicit current protocol required before enabling branched transport')
    if digest(np.asarray(schedule,float).tolist())!=rec['output_schedule_sha256']:
        raise ValueError('Injected current changed after explicit protocol preparation')

def _interface():
    p=ROOT/'data/2026-11-28-branched-morphology-N0321-v3/g7_interface_v3.py'
    name='_n0321_reviewed_interface_v3'
    if name not in sys.modules:
        spec=importlib.util.spec_from_file_location(name,p); module=importlib.util.module_from_spec(spec)
        sys.modules[name]=module; spec.loader.exec_module(module)
    return sys.modules[name]

def load_chain(path, key, K, *, expected_sha256):
    """Read the specified export only with its explicitly pinned file hash."""
    p=Path(path); raw=p.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=expected_sha256:
        raise ValueError('Chain export SHA-256 differs')
    chain=deepcopy(json.loads(raw)['chains'][key]['chains'][str(K)])
    _interface().validate_chain(chain)
    return chain

@dataclass(frozen=True)
class BranchedTransportParameters:
    chain:dict
    closure:str
    resistance_kind:str
    provenance:str
    chemical_cross_section:str
    traffic_path:dict
    electrical_reference:dict
    def record(self):
        if self.closure not in (CLOSURE,'shared_reactions_transport_only'):
            raise ValueError('Unknown branched transport reaction closure')
        if self.resistance_kind not in ('equivalent','fitted') or not self.provenance.strip():
            raise ValueError('Explicit resistance kind and provenance required')
        _interface().validate_chain(self.chain)
        if self.chemical_cross_section not in ('full_geometry','accessible_water'):
            raise ValueError('Choose chemical cross section explicitly')
        validate_traffic_path(self.chain,self.traffic_path)
        if self.electrical_reference.get('policy')!='density_HH_fixed_total_drives':
            raise ValueError('Explicit electrical reference required')
        return dict(chain=deepcopy(self.chain),chain_sha256=digest(self.chain),closure=self.closure,
                    resistance_kind=self.resistance_kind,provenance=self.provenance,
                    chemical_cross_section=self.chemical_cross_section,traffic_path=deepcopy(self.traffic_path),
                    electrical_reference=deepcopy(self.electrical_reference))

def geometry_from_chain(chain, template):
    """Fresh geometry preserving exported total areas/volumes, not old rest.

    Equivalent cylinders exist only for inherited aggregate geometry consumers;
    electrical/chemical axial transport is replaced by the actual ring edges.
    Traffic uses an explicit morphology path; this cylinder length is geometry only.
    """
    v=_interface().validate_chain(chain); A,V,f=v['A'],v['V'],v['frac']
    r=2*V[1:].sum()/A[1:].sum(); L=A[1:].sum()/(2*np.pi*r)
    d=4*V[0]/A[0]; ls=A[0]/(np.pi*d)
    out=replace(template,soma_area_um2=float(A[0]),soma_volume_um3=float(f*V[0]),
        soma_diameter_um=float(d),soma_length_um=float(ls),process_radius_um=float(r),process_length_um=float(L),
        process_accessible_fraction=float(f),axial_resistivity_ohm_cm=v['Ra'],
        provenance=f'G7 explicit export {digest(chain)}; equivalent cylinders only for aggregate owners; new reference, not old rest')
    out.validate()
    return out

def names(K):
    if type(K) is not int or K<1: raise ValueError('K must be a positive integer')
    return tuple(f'branched_ring{j+1}_{field}_contrast' for field in FIELDS for j in range(K-1))+tuple('branched_reaction_amount_'+f for f in FIELDS[1:])

def edge_rates(flows, capacity):
    """Positive edge flow k -> k+1, conservative amount/charge derivative."""
    flow=np.asarray(flows,float); cap=np.asarray(capacity,float)
    if flow.shape!=(len(cap)-1,) or not np.isfinite(flow).all() or not np.isfinite(cap).all() or np.any(cap<=0):
        raise ValueError('Finite edge flows and positive node capacities required')
    amount=np.r_[-flow,0.]+np.r_[0.,flow]
    return amount/cap

@njit
def adenylate_reaction_contrasts(pools, net_rate, water_weights):
    """Redistribute aggregate net conversions, returning deviations in uM/s.

    Every net-consuming species supplies its own withdrawals in proportion to
    its locally available amount. Pair the resulting transfers to net products
    in their host proportions. A net external input is uniform per unit water.
    The water-weighted mean of each row is zero. With zero external adenylate
    flux, all paired transfers also sum to zero within each ring.
    """
    rings = pools.shape[1]
    contrasts = np.zeros((3, rings))
    transferred = np.zeros(rings)
    demand = 0.
    production = 0.
    for species in range(3):
        rate = net_rate[species]
        if rate >= 0.:
            production += rate
            continue
        demand -= rate
        available = np.maximum(pools[species], 0.)
        mean_available = np.dot(water_weights, available)
        if mean_available <= 0.:
            raise ValueError("Aggregate host withdrawal from an empty adenylate donor")
        for ring in range(rings):
            delta = rate * (available[ring] / mean_available - 1.)
            contrasts[species, ring] = delta
            transferred[ring] -= delta
    if production > 0. and demand > 0.:
        paired_fraction = min(demand, production) / demand
        for species in range(3):
            if net_rate[species] > 0.:
                contrasts[species] = transferred * (paired_fraction * (net_rate[species] / production))
    return contrasts

def axial_law(thermal_mV, reference_uM):
    """Freeze one reference composition for the cable, independent of live states."""
    c = np.asarray(reference_uM, dtype=float)
    if (c.shape != (2,) or not np.all(np.isfinite(c)) or np.any(c <= 0.)
            or not math.isfinite(thermal_mV) or thermal_mV <= 0.):
        raise ValueError('Positive Na, K and RT/F required for axial electrodiffusion')
    return dict(law='Na_K_constant_field_equal_mobility_v1',
                thermal_mV=float(thermal_mV), reference_Na_K_uM=c.tolist(),
                conductance='G_nS at reference soma composition and zero gradient',
                scope='Na/K and twice the diffusive Ca amount carry current here. Cl remains aggregate. '
                      'Legacy D and axial Na fraction only describe removed host terms.')

def axial_coefficients(law, conductance_nS, conversion):
    if law != axial_law(law['thermal_mV'], law['reference_Na_K_uM']):
        raise ValueError('Unknown longitudinal transport')
    g = np.asarray(conductance_nS, dtype=float)
    if g.ndim != 1 or not np.isfinite(g).all() or np.any(g <= 0.):
        raise ValueError('Positive finite cable conductance required')
    # Calibrate permeability once, preserving dI/dV = G for homogeneous
    # reference concentrations. Both species used the same mobility in G7.
    return g * conversion * law['thermal_mV'] / sum(law['reference_Na_K_uM'])

def axial_ions(voltage_mV, pools, thermal_mV, permeability):
    """Scharfetter-Gummel form of constant-field transport on every edge.

    For u=(V_left-V_right)/(RT/F), J=P*(c_left*B(-u)-c_right*B(u)),
    B(u)=u/expm1(u). Use B(-x)=B(x)+x to avoid overflow and loss at u=0.
    No clipping of concentrations, no second charge flux.
    """
    u = (voltage_mV[:-1] - voltage_mV[1:]) / thermal_mV
    a = np.abs(u)
    # B(0)=1. This form never exponentiates a positive number.
    b = np.divide(a*np.exp(-a), -np.expm1(-a), out=np.ones_like(a), where=a!=0.)
    left, right = pools[:, :-1], pools[:, 1:]
    return permeability * ((left-right)*b + u*np.where(u>=0., left, right))



@njit
def check_axial_charge(flows, capac, voltage):
    for j in range(len(capac)):
        incoming=0.
        scale=0.
        for f in (1,5,6):
            left=flows[f,j-1] if j else 0.
            right=flows[f,j] if j+1<len(capac) else 0.
            valence=2. if f==1 else 1.
            incoming += valence*(left-right)
            scale += valence*(abs(left)+abs(right))
        electric=voltage[j]*capac[j]*CONVERSION/1000.
        if not math.isfinite(incoming) or not math.isfinite(electric) or abs(incoming-electric)>64.*np.finfo(np.float64).eps*scale:
            raise ArithmeticError('G7 axial charge mismatch Na K 2Ca at a node')

class Coupling:
    def __init__(self,metadata):
        self.metadata=deepcopy(metadata); self.offset=metadata['offset']; self.count=metadata['count']
        self.K=metadata['K']; self.A=np.array(metadata['area_um2']); self.V=np.array(metadata['water_um3'])
        self.C=np.array(metadata['capacitance_pF']); self.Cion=self.A/100.
        self.ca_capacity=np.array(metadata['calcium_capacity_um3'])
        self.q=np.array(metadata['q_water_um']); self.G=np.array(metadata['G_nS'])
        if metadata.get('version') != VERSION or 'axial_law' not in metadata:
            raise ValueError('Axial 2.7 requires a fresh initial state')
        self.thermal_mV=metadata['axial_law']['thermal_mV']
        self.permeability=axial_coefficients(metadata['axial_law'],self.G,CONVERSION)
        self.weights=np.tile(self.V[1:]/self.V[1:].sum(),(len(FIELDS),1))
        self.weights[0]=self.A[1:]/self.A[1:].sum()
        self.capacity=[self.C,self.ca_capacity,*([self.V]*5)]
    def reconstruct(self,state):
        z=np.asarray(state,float)
        if z.shape!=(self.offset+self.count,) or not np.isfinite(z).all():
            raise ValueError('Branched full state length/finite check failed')
        contrast=z[self.offset:self.offset+7*(self.K-1)].reshape(len(FIELDS),self.K-1)
        values=np.tile(z[list(PROCESS),None],(1,self.K))
        if self.K>1:
            values[:,:-1]+=contrast
            values[:,-1]-=np.sum(self.weights[:,:-1]*contrast,axis=1)/self.weights[:,-1]
        return np.c_[z[list(SOMA)],values]
    def validate_state(self,state):
        v=self.reconstruct(state)
        physical=v[1:].copy(); physical[0]+=self.metadata['basal_Ca_uM']
        if physical.min() < -1e-7: raise ValueError('Negative reconstructed ring concentration')
        return v
    def minimum_mobile(self,state):
        v=self.reconstruct(state)[1:].copy();v[0]+=self.metadata['basal_Ca_uM']
        return float(v.min())
    def finish(self,full_state,host_derivative,process_reactions,*,s2_frame=None):
        """Replace the existing axial terms and their boundary ledgers once."""
        z=np.asarray(full_state,float); d=np.asarray(host_derivative,float).copy()
        if d.shape!=(self.offset,) or not np.isfinite(d).all(): raise ValueError('Host derivative shape/finite check failed')
        m=self.metadata
        if s2_frame is None:v=self.reconstruct(z)
        else:
            s2,anchor,local=s2_frame
            if z.shape!=(self.offset+self.count,) or not np.isfinite(z).all():
                raise ValueError('Invalid physical G7 state')
        # Positive soma->process legacy amounts; counters retain their original units.
        oldflows=np.array([0.,d[147],d[156],d[157],d[158],-d[211],-d[212]])
        if s2_frame is None:
            newflows=np.zeros((len(FIELDS),self.K))
            newflows[1]=m['D_Ca_um2_s']*self.q*(v[1,:-1]-v[1,1:])
            newflows[2:5]=m['D_adenylate_um2_s']*self.q*(v[2:5,:-1]-v[2:5,1:])
            if self.K==4:
                from s2_coordinates import fluxes
                newflows[5:]=fluxes(self,z,z,np.zeros_like(z))[0][5:]
            else:
                newflows[5:]=axial_ions(v[0],v[5:],self.thermal_mV,self.permeability)
        else:
            newflows,rel=s2.fluxes(self,z,local,anchor)
        oldcable=m['old_G_nS']*(z[185]-z[192])
        olddiff=m['D_ion_um2_s']*m['old_connection_factor_um']*(-(z[219]-z[199]+z[220]-z[200]))/CONVERSION
        # Remove the old two-compartment Ca current with its original area-based capacitance.
        olddiff+=2.*oldflows[1]/CONVERSION
        edge_charge=newflows[5:].sum(axis=0)+2.*newflows[1]
        voltage_axial=edge_rates(edge_charge/CONVERSION,self.C)*1000.
        check_axial_charge(newflows,self.C,voltage_axial)
        old_voltage=np.array([-oldcable/self.C[0]-olddiff/self.Cion[0],
                               oldcable/self.C[1:].sum()+olddiff/self.Cion[1:].sum()])*1000.
        process_water = self.V[1:].sum()
        # Strip exactly the legacy soma boundary flux already applied by the host.
        net_rate = d[136:139] - oldflows[2:5] / process_water
        if self.K > 1:
            if s2_frame is None:
                contrast_rate = adenylate_reaction_contrasts(
                    v[2:5, 1:], net_rate, self.weights[2])
            else:
                contrast_rate=s2.donor_contrasts(self,z,rel,net_rate,adenylate_reaction_contrasts)
        from reaction_budget import compare
        compare(d,np.array([c[1:].sum() for c in self.capacity[1:]]),process_reactions)
        tails=[]; reactions=[]
        for f,(si,pi) in enumerate(zip(SOMA,PROCESS)):
            if f==0:
                local_s=d[si]-old_voltage[0]; local_p=d[pi]-old_voltage[1]
                transport=voltage_axial
            else:
                cap=self.capacity[f]
                local_s=d[si]+oldflows[f]/cap[0]
                local_p=d[pi]-oldflows[f]/cap[1:].sum()
                transport=edge_rates(newflows[f],cap)
                reactions.append(float(process_reactions[f-1]))
            if s2_frame is None:
                node_rate=np.r_[local_s,np.full(self.K,local_p)]+transport
                mean=float(np.dot(self.weights[f],node_rate[1:]))
                d[si]=node_rate[0]; d[pi]=mean
                tail = node_rate[1:-1] - mean
            else:
                d[si]=local_s+transport[0]
                d[pi],tail=s2.process_rates(local_p,transport[1:],self.weights[f])
            if self.K > 1 and 2 <= f <= 4:
                # The last ring is reconstructed from the weighted mean.
                tail += contrast_rate[f-2, :-1]
            tails.extend(tail)
        d[147]=newflows[1,0]; d[156:159]=newflows[2:5,0]
        d[211:213]=-newflows[5:,0]; d[231:233]=newflows[5:,0]
        return np.r_[d,tails,reactions]
    def checks(self,states):
        max_mean=0.; minimum=float('inf'); max_ledger=0.
        states=np.asarray(states,float)
        if states.ndim!=2 or len(states)==0:raise ValueError('Nonempty trajectory required')
        first=states[0]; v0=self.reconstruct(first)
        boundary=(147,156,157,158,231,232); ro=self.offset+7*(self.K-1)
        for state in states:
            v=self.reconstruct(state)
            max_mean=max(max_mean,float(np.max(abs(np.sum(v[:,1:]*self.weights,axis=1)-np.asarray(state)[list(PROCESS)]))))
            physical=v[1:].copy();physical[0]+=self.metadata['basal_Ca_uM'];minimum=min(minimum,float(physical.min()))
            for f,bi in enumerate(boundary,1):
                amount=float(np.dot(v[f,1:]-v0[f,1:],self.capacity[f][1:]))
                imported=float(state[bi]-first[bi]); reacted=float(state[ro+f-1]-first[ro+f-1])
                residual=abs(amount-imported-reacted)/max(1.,abs(amount),abs(imported),abs(reacted))
                max_ledger=max(max_ledger,residual)
        return dict(branched_reconstructed_mean_abs=max_mean,branched_negative_concentration=max(0.,-minimum),
                    branched_amount_ledger_relative=max_ledger)
    def balance_report(self,states):
        """Per-species aggregate amounts with an explicit, provisional roundoff budget.

        No tolerance is fitted to the observed residual. Pool and counter terms
        reflect finite-precision storage, not proof of conservation below them.
        The pure-transport real-solver V0 must measure its own error floor.
        """
        states=np.asarray(states,float)
        if states.ndim!=2 or not len(states):raise ValueError('Nonempty compatible states required')
        values=[self.reconstruct(z) for z in states]
        policy=dict(policy=LEDGER_POLICY,rtol=LEDGER_RTOL,pool_rtol=LEDGER_POOL_RTOL,
                    counter_eps_factor=LEDGER_COUNTER_EPS_FACTOR,real_solver_validated=False)
        if len(states)<2:return dict(status='not_assessed',reason='At least two states required',**policy)
        first=states[0];v0=values[0];ro=self.offset+7*(self.K-1);items=[]
        for f,bi in enumerate((147,156,157,158,231,232),1):
            cap=self.capacity[f][1:];samples=[]
            ca0=self.metadata['basal_Ca_uM'] if f==1 else 0.
            pool0=math.fsum((abs(v0[f,1:]+ca0)*cap).tolist())
            for index,(z,v) in enumerate(zip(states,values)):
                change=math.fsum(((v[f,1:]-v0[f,1:])*cap).tolist())
                imported=float(z[bi]-first[bi]);reacted=float(z[ro+f-1]-first[ro+f-1])
                scale=max(1.,abs(change),abs(imported),abs(reacted))
                residual=abs(math.fsum([change,-imported,-reacted]))
                pool=max(pool0,math.fsum((abs(v[f,1:]+ca0)*cap).tolist()))
                counter_scale=math.fsum([abs(float(z[bi])),abs(float(first[bi])),abs(float(z[ro+f-1])),abs(float(first[ro+f-1]))])
                flow_budget=LEDGER_RTOL*scale;pool_budget=LEDGER_POOL_RTOL*pool
                counter_budget=LEDGER_COUNTER_EPS_FACTOR*np.finfo(float).eps*counter_scale
                allowance=math.fsum([flow_budget,pool_budget,counter_budget])
                if not np.isfinite([change,imported,reacted,residual,pool,counter_scale,allowance]).all():
                    raise ValueError('Nonfinite amount or numerical allowance')
                samples.append(dict(index=index,residual_uM_um3=residual,normalization_uM_um3=scale,
                    pool_uM_um3=pool,flow_allowance_uM_um3=flow_budget,pool_allowance_uM_um3=pool_budget,
                    counter_allowance_uM_um3=float(counter_budget),allowance_uM_um3=allowance,
                    acceptance_ratio=residual/allowance))
            ratio=max(x['acceptance_ratio'] for x in samples)
            items.append(dict(field=FIELDS[f],max_absolute_residual_uM_um3=max(x['residual_uM_um3'] for x in samples),
                max_relative_residual=max(x['residual_uM_um3']/x['normalization_uM_um3'] for x in samples),
                largest_normalization_uM_um3=max(x['normalization_uM_um3'] for x in samples),
                max_acceptance_ratio=ratio,pass_=bool(ratio<=1.),samples=samples))
        return dict(status='pass' if all(x['pass_'] for x in items) else 'fail',**policy,
            normalization='max(1 uM*um3, abs(delta amount), abs(boundary integral), abs(reaction integral)), independently per species',
            allowance='rtol*normalization + pool_rtol*max(initial/current absolute physical pool) + 8*eps*sum(abs(initial/current boundary/reaction ledgers))',
            calcium='Stationary-buffer capacity and basal Ca included in physical pool',
            scope='Whole dendrite only; internal redistribution unassessed; discrepancies below allowance unresolved',fields=items)
    def require_balance(self,states):
        report=self.balance_report(states)
        if report['status']!='pass':raise ArithmeticError('Branched amount balance prevents checkpoint export: '+json.dumps(report,allow_nan=False))
        return report
    def observe(self,states):
        values=np.array([self.reconstruct(z) for z in states])
        return dict(version=VERSION,fields=FIELDS,nodes=('soma',)+tuple(f'dendrite_ring_{i}' for i in range(1,self.K+1)),
                    values=values,ownership=self.metadata,checks=self.checks(states),balance_acceptance=self.balance_report(states),
                    local_HH=False,distributed_organelle_chemistry=False,
                    scope='Live conservative axial transport; membrane and net biochemical rates use host means, with donor-weighted adenylate allocation. Not the standalone G4/G6 active cable.')

def prepare(base,columns,options,checkpoint,initialize,geometry,water,HH_context,ion_vector,basal_Ca,soma_kappa):
    if not isinstance(options,BranchedTransportParameters) or type(initialize) is not bool:
        raise ValueError('Explicit branch parameters and boolean initialize flag required')
    b=np.asarray(base,float); rec=options.record(); v=_interface().validate_chain(rec['chain']); K=v['K']
    # The run validates each full current schedule before setup. Only its physical
    # policy belongs to the static configuration reused by a continuation.
    reference=rec['electrical_reference']
    protocol=reference.get('injection_protocol')
    if protocol is not None:
        reference['injection_protocol']={key:protocol[key] for key in ('mode','factor','scope')}
    geometry.validate()
    verify_legacy_sources()
    ion_vector=np.asarray(ion_vector,float)
    if ion_vector.ndim!=1 or len(ion_vector)<14 or not np.isfinite(ion_vector).all() or ion_vector[12]<0 or not 0<=ion_vector[13]<=1:
        raise ValueError('Invalid host ion diffusion/charge partition')
    if not np.isfinite(basal_Ca) or basal_Ca<0:raise ValueError('Invalid basal calcium')
    if b.ndim!=1 or len(b)<239 or len(columns)!=len(b) or not np.isfinite(b).all(): raise ValueError('Complete finite host required')
    if not bool(ion_vector[0]): raise ValueError('This G7 stage requires the existing active Na/K owner')
    A,V=v['A'],v['Vacc']; hostA=np.array([geometry.soma_area_um2,geometry.process_area_um2])
    hostV=np.array([geometry.soma_volume_um3,geometry.process_volume_um3])
    if not np.allclose(hostA,[A[0],sum(A[1:])],rtol=1e-12,atol=0) or not np.allclose(hostV,[V[0],sum(V[1:])],rtol=1e-12,atol=0):
        raise ValueError('Host areas/reference volumes differ from chain; build an explicit new geometry, never silently rescale a checkpoint')
    if water is not None and not np.allclose(water['mobile_water_volume_um3'],hostV,rtol=1e-12,atol=0):
        raise ValueError('Host water differs from exported accessible water')
    R=v['Req'] if options.resistance_kind=='equivalent' else v['Rfit']
    if options.resistance_kind=='fitted':
        raise ValueError('Fitted resistances require a membrane-specific validity gate; only equivalent cable is connected in this stage')
    if not np.isfinite(HH_context[0]) or HH_context[0]<=0: raise ValueError('Positive capacitance required')
    if not np.isclose(float(HH_context[0])*100.,A.sum(),rtol=1e-12,atol=0):
        raise ValueError('Capacitance must equal total membrane area / 100 (host cm=1)')
    if not np.array_equal(np.asarray(HH_context),rec['electrical_reference']['profile_c']):
        raise ValueError('Changed electrical reference; build a new explicit origin')
    section=1. if options.chemical_cross_section=='full_geometry' else v['frac']
    ca=V*np.r_[1+float(soma_kappa),np.full(K,1+float(geometry.process_kappa))]
    if not np.isfinite(ca).all() or np.any(ca<=0):raise ValueError('Invalid calcium capacities')
    labels=names(K); code_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    meta=dict(version=VERSION,axial_law=axial_law(ion_vector[1],b[199:201]),offset=len(b),count=len(labels),physical_states=7*(K-1),bookkeeping_states=6,K=K,
        columns=list(labels),parameters=rec,code_sha256=code_sha,area_um2=A.tolist(),water_um3=V.tolist(),
        capacitance_pF=(HH_context[0]*A/A.sum()).tolist(),calcium_capacity_um3=ca.tolist(),
        q_water_um=(section*v['Ra']*.01/v['Req']).tolist(),G_nS=(1000/R).tolist(),
        chemical_section_multiplier=float(section),chemical_cross_section=options.chemical_cross_section,
        traffic_path=deepcopy(options.traffic_path),legacy_sources=verify_legacy_sources(),
        ledger_acceptance_rtol=LEDGER_RTOL,ledger_pool_rtol=LEDGER_POOL_RTOL,ledger_counter_eps_factor=LEDGER_COUNTER_EPS_FACTOR,ledger_policy=LEDGER_POLICY,ledger_real_solver_validated=False,independent_process_routes=True,ledger_scope='Whole dendrite amounts only; internal ring redistribution requires a separate analytic transport test',
        first_edge_G_over_legacy=float((1000/R[0])/geometry.axial_conductance_nS),
        first_edge_chemical_over_legacy=float((section*v['Ra']*.01/v['Req'][0])/geometry.connection_factor_um),
        adenylate_contrasts_frozen=False, adenylate_reaction_policy=CLOSURE,
        old_G_nS=float(geometry.axial_conductance_nS),old_connection_factor_um=float(geometry.connection_factor_um),
        D_Ca_um2_s=float(geometry.free_ca_diffusion_um2_s),D_adenylate_um2_s=float(geometry.adenylate_diffusion_um2_s),
        D_ion_um2_s=float(ion_vector[12]),axial_Na_fraction=float(ion_vector[13]),basal_Ca_uM=float(basal_Ca),
        ownership='Legacy process is the weighted mean, not extra mass. Host net adenylate rates preserved by species; paired amounts distributed by donor availability. Existing pumps and organelle budgets remain single-owned.',
        limitations=['Shared membrane gates/reaction rates, not node-local HH; no G4/G6 propagation claim.',
                    'Cl/PCr/proteins/RNA/organelles remain aggregate host owners; no new distribution inferred.',
                    'Traffic uses morphology maximum path, an explicit upper-distance approximation, not a local delivery distribution.',
                    'Fresh geometry requires fresh baseline; geometry-changing historical checkpoint migration is rejected.'])
    saved=(checkpoint or {}).get('branched_transport')
    if saved is not None:
        if initialize or saved!=meta:raise ValueError('Branched code/geometry/parameters changed; explicit migration required')
        if len(checkpoint['baseline_state'])!=len(b)+len(labels) or np.any(np.asarray(checkpoint['baseline_state'])[len(b):]!=0):
            raise ValueError('Changed branched baseline contrasts')
        coupling=Coupling(meta);coupling.validate_state(checkpoint['state'])
        return np.r_[b,np.zeros(len(labels))],coupling,False
    if (checkpoint is not None)!=initialize:raise ValueError('Explicit branched_initialize_checkpoint required only for compatible parent checkpoint')
    coupling=Coupling(meta)
    parent=np.asarray(checkpoint['state'] if checkpoint is not None else b,float)
    coupling.validate_state(np.r_[parent,np.zeros(len(labels))])
    return np.r_[b,np.zeros(len(labels))],coupling,checkpoint is not None

def migrate_parent_checkpoint(checkpoint,coupling,config,columns,base,schema,fingerprint,start):
    """Same-geometry refinement: preserve every existing slot, counter and time."""
    sys.path.insert(0,str(ROOT/'data/neuron-model'))
    from model_contracts import state_schema,check_checkpoint_schema
    off=coupling.offset; parent=dict(config); parent.pop('branched_transport')
    source_schema=state_schema(columns[:off],parent)
    if checkpoint.get('state_schema') is None:raise ValueError('Explicit parent schema required')
    check_checkpoint_schema(checkpoint,source_schema)
    if checkpoint['fingerprint']!=digest(parent) or checkpoint['time_s']!=start or not np.array_equal(checkpoint['baseline_state'],base[:off]):
        raise ValueError('Parent geometry/config/baseline/time changed; no implicit mass migration')
    old=np.asarray(checkpoint['state'],float)
    if old.shape!=(off,) or not np.isfinite(old).all(): raise ValueError('Invalid parent state')
    out=deepcopy(checkpoint)
    out.update(state=np.r_[old,np.zeros(coupling.count)].tolist(),baseline_state=np.asarray(base).tolist(),state_schema=schema,
        fingerprint=fingerprint,branched_transport=deepcopy(coupling.metadata),
        branched_migration=dict(policy='same_geometry_uniform_refinement',parent_states_preserved=off,
            all_old_counters_preserved=True,new_material=0,from_schema=source_schema,from_fingerprint=checkpoint['fingerprint']))
    coupling.validate_state(out['state']); return out
