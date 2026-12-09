"""Codex 2026-11-28. N11.1.1 optional host coupling of reviewed Claude v2.

One 21-state tail; no isotopic host surrogate, no separate ATP pool.
Lumen/cytoplasm exchange is internal. Legacy ion/acid checks include that
inventory explicitly. Default host (parameters=None) stays unchanged.
"""
from dataclasses import dataclass, field, asdict, replace
from pathlib import Path
import hashlib
import json
import sys
import numpy as np

D = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(D/'neuron-model'))
from model_contracts import load_module, state_schema, check_checkpoint_schema
B = load_module(D/'2026-11-28-lysosome-N1111-fixes/lysosome_branch_v2.py', 'lysosome_branch_v2_claude')
VERSION = 'lysosome-host/1.1'
NAMES = tuple(n for n, _ in B.BASE_NAMES)
SCHEMA_KEY = 'lysosome_v2'
HOST_MAP = {'peptides_514':514, 'free_AA_515':515, 'hydrolyzed_519':519,
            'exported_520':520, 'returned_521':521, 'unrecovered_522':522,
            'cytoplasmic_AA_497':497, 'ATP_120':120, 'ADP_121':121, 'other_ATP_125':125}
# Actual replacement ledgers of the existing owners, never the net ATP debit.
BACKGROUND_LEDGER_INDICES = (256,329,341,402,496,561)
CONTROL_NAMES = {'pump_support','leak_scale','protonophore_cm_s','pump_dG_kT','pump_sat_rel'}

def digest(x):
    return hashlib.sha256(json.dumps(x, sort_keys=True, allow_nan=False).encode()).hexdigest()

def sources():
    paths = [Path(__file__), Path(B.__file__), Path(B.LC1.__file__), B.TABLE_4D,
             D/'2026-10-30-nuclear-recycling/recycling.py',
             D/'2026-10-28-takeuchi-balaji/adaptive_recycling_neuron.py']
    return {str(p.relative_to(D)).replace('\\','/'):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}

def validate_controls(c):
    if set(c)-CONTROL_NAMES:
        raise ValueError('Unknown lysosome control')
    for k,v in c.items():
        if not np.isfinite(v) or (k!='pump_dG_kT' and v<0):
            raise ValueError('Finite nonnegative lysosome controls required')
    return dict(c)

@dataclass(frozen=True)
class LysosomeCouplingParameters:
    module_parameters: dict = field(default_factory=dict)
    reference_mode: str = 'connection'
    static_controls: dict = field(default_factory=dict)

    def record(self):
        if self.reference_mode not in ('connection','parameters'):
            raise ValueError('reference_mode must be connection/parameters')
        p = B.BranchParameters(**self.module_parameters)
        p.validate()
        if p.tracer:
            raise ValueError('Host cytoplasmic/protein tracer is not connected; use the separate bench')
        if p.ClC_per_um2>0 and p.P_Cl_cm_s>0:
            raise ValueError('Combined ClC/channel stationary reference not yet supported')
        return dict(module_parameters=dict(self.module_parameters), reference_mode=self.reference_mode,
                    static_controls=validate_controls(self.static_controls))

def align_schedule(schedule, segments, options):
    if schedule is None:
        return [{} for _ in segments]
    records = list(schedule)
    last = None
    for r in records:
        if set(r)!={'start_s','end_s','controls'}:
            raise ValueError('Lysosome schedule requires start_s/end_s/controls')
        a,b=r['start_s'],r['end_s']
        if not np.isfinite([a,b]).all() or a>=b or (last is not None and a!=last):
            raise ValueError('Contiguous finite lysosome schedule required')
        last=b
        validate_controls(r['controls'])
        if set(r['controls']) & set(options.static_controls):
            raise ValueError('Duplicate static/scheduled lysosome control')
    out=[]
    for row in segments:
        hits=[r for r in records if r['start_s']<=row[0] and r['end_s']>=row[1]]
        if len(hits)!=1:
            raise ValueError('Split host segments at every lysosome schedule edge; full coverage required')
        out.append(dict(hits[0]['controls']))
    return out

class Coupling:
    def __init__(self, branch, metadata):
        self.branch, self.metadata = branch, metadata
        self.offset=metadata['offset']
        self.stop=self.offset+len(NAMES)
        self.acid=metadata['acid_offset']
        self.chloride=metadata['chloride_offset']
        self.water=metadata['soma_water_ratio']
        self.acid_parameters=metadata['acid_parameters']
        self.diag={'minimum_residual_background_uM_s':None}

    def pH_C(self,z):
        p=self.acid_parameters
        return p['resting_pH']-z[self.acid]/(self.water*1000*p['buffer_mM_per_pH'])

    def validate_state(self,z):
        z=np.asarray(z,float)
        if z.shape!=(self.stop,) or not np.isfinite(z).all():
            raise ValueError('Invalid full state size/finite values at lysosome connection or restart')
        if z[514]<0 or z[515]<0:
            raise ValueError('Negative host lysosomal peptide or amino-acid pool')
        y=np.asarray(z[self.offset:self.stop],float)
        if y.shape!=(len(NAMES),) or not np.isfinite(y).all():
            raise ValueError('Invalid lysosome state size/finite values')
        if not 3<=self.branch.pH(y)<=8.5 or min(y[1:4])<0 or not 0<=y[5]<=1 or y[6]<0 or y[6]>z[515]+1e-10:
            raise ValueError('Invalid lysosome pools, class subset, pH or assembly')

    def finish(self,z,full_z,derivative,nrv,nrcontrol,nucv,ATP0,underlying_other,other_ref,controls):
        if not np.isclose(nrv[3],self.branch.p.hydrolysis_s,rtol=0,atol=0) or nrv[4]!=self.branch.p.export_s or nrv[1]!=self.branch.p.recoverable:
            raise ValueError('Lysosome/host queue constants differ')
        energy=max(z[120],0.)/(nucv[8]+max(z[120],0.))*(nucv[8]+ATP0)/ATP0
        c=dict(self.metadata['options']['static_controls'],**controls)
        # All these slots exist because the host requires the complete ISR topology.
        replaced=float(sum(derivative[i] for i in BACKGROUND_LEDGER_INDICES))
        if replaced < -1e-10 or underlying_other-replaced < -1e-9:
            raise ValueError('Existing owners already overdraw the background ATP allocation')
        inp=B.BranchInputs(ATP_uM=float(z[120]),ADP_uM=float(z[121]),pH_C=float(self.pH_C(z)),
            K_C_mM=float(z[200]/1000),Na_C_mM=float(z[199]/1000),Cl_C_mM=float(z[self.chloride]/1000),
            L_uM=float(z[514]),A_uM=float(z[515]),
            hydrolysis_host_uM_s=max(z[514],0.)/nrv[3]*nrcontrol[1]*max(z[72],0.),
            export_support=float(nrcontrol[2]),energy_gate=float(min(1.,energy)),
            underlying_other_uM_s=float(underlying_other),other_ref_uM_s=float(other_ref),
            already_replaced_uM_s=replaced,soma_water_ratio=self.water,**c)
        r=self.branch.evaluate(full_z[self.offset:self.stop],inp)
        h=r['host']
        out=np.array(derivative,copy=True)
        for k,i in HOST_MAP.items():out[i]+=h[k]
        # Written before water scaling: acid is amount/Vref, Na/K/Cl will be scaled once.
        out[self.acid]+=h['cyt_acid_equivalents_uM_s']
        out[self.chloride]+=h['cyt_Cl_uM_s']
        out[200]+=h['cyt_K_uM_s'];out[199]+=h['cyt_Na_uM_s']
        residual=float(h['residual_background'])
        prev=self.diag['minimum_residual_background_uM_s']
        self.diag['minimum_residual_background_uM_s']=residual if prev is None else min(prev,residual)
        if not np.isfinite(r['d']).all() or not np.isfinite(list(h.values())).all():
            raise ValueError('Nonfinite lysosome output')
        return out,r['d']

    def internal_delta(self,states,baseline,kind):
        col={'H':0,'Cl':1,'K':2,'Na':3}[kind]
        return self.branch.to_soma*(np.asarray(states)[...,self.offset+col]-baseline[self.offset+col])

    def acid_check_view(self,z,base):
        out=np.array(z,copy=True)
        out[:,self.acid]+=self.internal_delta(z,base,'H')
        return out

    def checks(self,z,base):
        return self.branch.host_checks(z[:,self.offset:self.stop],base[self.offset:self.stop],z[:,515])

    def observe(self,z,base):
        return dict(version=VERSION,offset=self.offset,columns=NAMES,
            pH_lumen=np.array([self.branch.pH(y) for y in z[:,self.offset:self.stop]]),
            pH_cytoplasm=np.array([self.pH_C(y) for y in z]),
            balances=self.branch.balance_report(z[:,self.offset:self.stop],base[self.offset:self.stop],z[:,515]),
            internal_lumen_amount_change_uM={k:self.internal_delta(z,base,k) for k in ('H','Cl','K','Na')},
            diagnostics=dict(self.diag),tracer_connected=False,mitochondrial_queue_connected=False,
            population_bridge_N1113=False,human_calibrated=False)

def prepare(base,columns,options,checkpoint,initialize,acid_offset,chloride_offset,acid_parameters,water,nrv,soma_volume):
    if not isinstance(options,LysosomeCouplingParameters) or not isinstance(initialize,bool):
        raise ValueError('Explicit LysosomeCouplingParameters and boolean initialization flag required')
    base=np.asarray(base,float)
    if base.ndim!=1 or not np.isfinite(base).all():
        raise ValueError('Host baseline must be finite and one-dimensional')
    requested=options.record()
    if acid_offset is None or chloride_offset is None or nrv is None or len(base)<562:
        raise ValueError('Lysosome requires explicit acid/chloride and complete recycling/ISR owners')
    off=len(base)
    ratio=1. if water is None else water['water_to_reference_ratio'][0]
    saved=(checkpoint or {}).get('lysosome')
    common=dict(version=VERSION,offset=off,count=len(NAMES),physical_states=7,bookkeeping_states=14,
        schema_key=SCHEMA_KEY,options=requested,acid_offset=acid_offset,chloride_offset=chloride_offset,
        acid_parameters=asdict(acid_parameters),soma_water_ratio=float(ratio),sources=sources())
    if saved is not None:
        if initialize or any(saved[k]!=v for k,v in common.items()):
            raise ValueError('Lysosome code/options/host changed; explicit migration required')
        branch=B.LysosomeBranch(B.BranchParameters(**saved['branch']['parameters']))
        if digest(branch.config())!=saved['branch_digest']:
            raise ValueError('Lysosome dependency/config changed')
        cp=Coupling(branch,saved)
        cp.validate_state(np.asarray(checkpoint['state']))
        tail=np.asarray(saved['baseline_tail'],float)
        if tail.shape!=(len(NAMES),) or not np.isfinite(tail).all():
            raise ValueError('Invalid lysosome baseline tail')
        return np.r_[base,tail],cp,False
    if (checkpoint is not None)!=initialize:
        raise ValueError('Use explicit lysosome_initialize_checkpoint only for a parent checkpoint')
    initial=np.asarray(checkpoint['state'] if checkpoint is not None else base,float)
    if initial.shape!=(off,) or not np.isfinite(initial).all():
        raise ValueError('Invalid parent state for lysosome connection')
    p=B.BranchParameters(**options.module_parameters)
    if options.reference_mode=='connection':
        ph=acid_parameters.resting_pH-initial[acid_offset]/(ratio*1000*acid_parameters.buffer_mM_per_pH)
        p=replace(p,ATP_ref_uM=float(initial[120]),ADP_ref_uM=float(initial[121]),pH_C=float(ph),
            K_C_mM=float(initial[200]/1000),Na_C_mM=float(initial[199]/1000),Cl_C_mM=float(initial[chloride_offset]/1000),
            soma_volume_um3=float(soma_volume),hydrolysis_s=float(nrv[3]),export_s=float(nrv[4]),recoverable=float(nrv[1]),
            input_ref_uM_s=float(initial[515]/nrv[4]/nrv[1]))
    if p.soma_volume_um3!=soma_volume or (p.hydrolysis_s,p.export_s,p.recoverable)!=(nrv[3],nrv[4],nrv[1]):
        raise ValueError('Explicit lysosome geometry/queue reference differs from host')
    branch=B.LysosomeBranch(p)
    tail=branch.initial_state(float(initial[515]))
    metadata=dict(common,branch=branch.config(),branch_digest=digest(branch.config()),baseline_tail=tail.tolist(),
        initial_host_state_sha256=hashlib.sha256(initial.tobytes()).hexdigest(),
        ownership='Fixed N11.1.1 population; internal cytoplasm exchange; no N11.1.3 count/pH bridge',
        limitations='No host tracer or mitochondrial AA queue; mixed donor temperature and empirical AA laws remain scenarios')
    cp=Coupling(branch,metadata);cp.validate_state(np.r_[initial,tail])
    return np.r_[base,tail],cp,checkpoint is not None

def migrate_parent_checkpoint(checkpoint,coupling,config,columns,base,schema,fingerprint,start):
    off=coupling.offset
    if not np.isfinite(np.asarray(base,float)).all() or not np.isfinite(np.asarray(checkpoint['baseline_state'],float)).all():
        raise ValueError('Migration baseline must be finite')
    coupling.validate_state(np.r_[checkpoint['state'],coupling.metadata['baseline_tail']])
    parent=dict(config);parent.pop('lysosome')
    source_schema=state_schema(columns[:off],parent)
    if checkpoint.get('state_schema') is None:
        raise ValueError('First connection requires an explicit source schema')
    check_checkpoint_schema(checkpoint,source_schema)
    if checkpoint['fingerprint']!=digest(parent) or checkpoint['time_s']!=start or not np.array_equal(checkpoint['baseline_state'],base[:off]):
        raise ValueError('Parent fingerprint/time/baseline changed before lysosome connection')
    out=dict(checkpoint)
    out.update(state=np.r_[checkpoint['state'],coupling.metadata['baseline_tail']].tolist(),baseline_state=base.tolist(),
        state_schema=schema,fingerprint=fingerprint,lysosome=coupling.metadata,
        lysosome_migration=dict(from_schema=source_schema,from_fingerprint=checkpoint['fingerprint'],
            host_states_preserved=off,new_lumen_inventory='explicit first attachment; not a mass-neutral repartition'))
    return out
