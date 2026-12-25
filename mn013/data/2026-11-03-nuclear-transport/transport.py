"""[codex] 2026-11-03. Finite, conservative alpha/beta/CAS/NTF2/Ran transport.

All amounts are uM per cytoplasmic reference volume, including nuclear pools.
This is a scenario model, not a fit to human MN kinetics or the Riddick model.
TDP pools partition existing intact U+P; synthesis/loss and nucleotide recharge
remain owned by the host. Bound and free nuclear intact TDP retain the host's
functional equivalence assumption. RNA binding/retention is unresolved.
"""
from dataclasses import dataclass, asdict
import numpy as np
from numba import njit

SPECIES=('TDP_c','TDP_n','KPNA_c','KPNA_n','KPNB1_c','KPNB1_n',
 'KPNA_KPNB1_c','KPNA_KPNB1_n','TDP_KPNA_KPNB1_c','TDP_KPNA_KPNB1_n',
 'KPNB1_RanGTP_c','KPNB1_RanGTP_n','CAS_c','CAS_n','CAS_KPNA_RanGTP_c',
 'CAS_KPNA_RanGTP_n','RanGDP_c','RanGDP_n','RanGTP_c','RanGTP_n',
 'NTF2_c','NTF2_n','NTF2_RanGDP_c','NTF2_RanGDP_n')
COUNTERS=('RCC1_forward','RCC1_reverse','RanGTP_hydrolyzed','carrier_TDP_in',
 'carrier_TDP_out','passive_TDP_in','passive_TDP_out','TDP_loss','TDP_supply')
NAMES=tuple('nct_'+s+'_uM_cyt_equiv' for s in SPECIES+COUNTERS)
SIZE=len(NAMES)
GROUPS={'TDP':[0,1,8,9], 'KPNA':[2,3,6,7,8,9,14,15],
 'KPNB1':[4,5,6,7,8,9,10,11], 'CAS':[12,13,14,15],
 'Ran':[10,11,14,15,16,17,18,19,22,23], 'NTF2':[20,21,22,23]}
GBOUND=np.array([10,11,14,15,18,19])
CONTROL_NAMES=('import_binding','facilitated_pore','RCC1','RanGAP_RanBP','NTF2_binding','CAS_binding','passive_pore')
CARRIER_SPECIES=('KPNB1','KPNA_KPNB1','TDP_KPNA_KPNB1','KPNB1_RanGTP',
                 'CAS','CAS_KPNA_RanGTP','NTF2','NTF2_RanGDP')
PASSIVE_CONTROL_NAMES=('passive_TDP','passive_Ran','passive_competitor')
CARRIER_CONTROL_NAMES=('carrier_cargo','carrier_empty_importin','carrier_Ran_complex','carrier_free_CAS_NTF2')
EXTENDED_CONTROL_NAMES=CONTROL_NAMES+PASSIVE_CONTROL_NAMES+CARRIER_CONTROL_NAMES
DIMER_CONTROL_NAMES=EXTENDED_CONTROL_NAMES+('carrier_empty_dimer',)
# Indices in EXTENDED_CONTROL_NAMES, ordered as CARRIER_SPECIES.
CARRIER_CONTROL_INDEX=(11,11,10,12,13,12,13,12)
COMPETITOR_SPECIES=('competitor_c','competitor_n','competitor_KPNA_KPNB1_c','competitor_KPNA_KPNB1_n')
COMPETITOR_NAMES=tuple('nct_'+s+'_uM_cyt_equiv' for s in COMPETITOR_SPECIES)
COMPETITOR_FIELDS=('competitor_total_uM','competitor_association_uM_inv_s',
                   'competitor_dissociation_s_inv','competitor_passive_permeability_s_inv',
                   'competitor_carrier_permeability_s_inv')

@dataclass(frozen=True)
class NuclearTransportParameters:
    nuclear_to_cytoplasmic_volume:float=.25
    KPNA_total_uM:float=.3
    KPNB1_total_uM:float=.5
    CAS_total_uM:float=.3
    Ran_total_uM:float=2.
    NTF2_total_uM:float=.2
    initial_nuclear_RanGTP_fraction:float=.2
    association_uM_inv_s:float=.05
    dissociation_s_inv:float=.005
    Ran_release_uM_inv_s:float=.2
    CAS_assembly_uM_inv2_s:float=.2
    NTF2_association_uM_inv_s:float=1.
    NTF2_release_s_inv:float=.1
    RCC1_exchange_uM_inv_s:float=.005
    RCC1_reverse_ratio:float=1.
    RanGAP_s_inv:float=.1
    facilitated_permeability_s_inv:float=.05
    passive_TDP_permeability_s_inv:float=1e-5
    passive_Ran_permeability_s_inv:float=.001
    pore_load_half_uM:float=10.
    provenance:str='U40: all MN kinetic/pool/volume values are assumptions; architecture Riddick2005/2007, Gorlich2003 and Pinarbasi2018. No imported HeLa rates or fitted MN kinetics.'
    # [codex] 2026-11-21. Optional reciprocal per-carrier clearances / Vcyt.
    # None retains the original scalar permeability and original 20-vector.
    carrier_permeabilities_s_inv:tuple|None=None
    # None disables the extension; explicit zero retains four empty states.
    # Unspecified rates inherit the selected TDP proxy; no calibrated cargo.
    competitor_total_uM:float|None=None
    competitor_association_uM_inv_s:float|None=None
    competitor_dissociation_s_inv:float|None=None
    competitor_passive_permeability_s_inv:float|None=None
    competitor_carrier_permeability_s_inv:float|None=None
    def vector(self):
        v=np.array([getattr(self,k) for k in self.__dataclass_fields__ if k not in ('provenance','carrier_permeabilities_s_inv')+COMPETITOR_FIELDS],float)
        if not np.isfinite(v).all() or np.any(v<0) or v[0]<=0 or v[19]<=0 or not 0<=v[6]<=1 or not self.provenance.strip():
            raise ValueError('Finite nonnegative transport parameters; positive volume and pore half-load; Ran fraction in [0,1]')
        if self.carrier_permeabilities_s_inv is not None:
            p=np.asarray(self.carrier_permeabilities_s_inv,float)
            if p.shape!=(8,) or not np.isfinite(p).all() or np.any(p<0):
                raise ValueError('Eight finite nonnegative reciprocal carrier permeabilities required')
            v=np.r_[v,p]
        if self.competitor_total_uM is None:
            if any(getattr(self,k) is not None for k in COMPETITOR_FIELDS[1:]):
                raise ValueError('Competitor rates require an explicit competitor pool')
        else:
            fallback=(self.competitor_total_uM,v[7],v[8],v[17],v[22] if len(v)==28 else v[16])
            extra=np.array([fallback[i] if getattr(self,k) is None else getattr(self,k) for i,k in enumerate(COMPETITOR_FIELDS)],float)
            if not np.isfinite(extra).all() or np.any(extra<0):
                raise ValueError('Finite nonnegative competitor pool and rates required')
            # Active layout: 20 original + 8 carrier rates + 5 cargo parameters.
            if len(v)==20:v=np.r_[v,np.full(8,v[16])]
            v=np.r_[v,extra]
        return v

def parameter_record(parameters):
    """Keep legacy checkpoint fingerprints when the new option is unused."""
    record=asdict(parameters)
    if record.get('carrier_permeabilities_s_inv') is None:
        record.pop('carrier_permeabilities_s_inv',None)
    for key in COMPETITOR_FIELDS:
        if record.get(key) is None:record.pop(key,None)
    return record

@njit
def state_size(v):
    return SIZE+4 if len(v)==33 else SIZE

def names(v):
    return NAMES+COMPETITOR_NAMES if len(v)==33 else NAMES

@njit
def pore_load(x,r):
    load=0.
    for i in (4,6,8,10,12,14,20,22):load+=max(x[i],0.)+max(x[i+1],0.)/r
    if len(x)>SIZE:load+=max(x[35],0.)+max(x[36],0.)/r
    return load

# Sensitivity grids, NOT measured ranges or biological bounds.
RANGES=dict(nuclear_to_cytoplasmic_volume=[.1,.25,.5],KPNA_total_uM=[0.,.1,.3,1.],
 KPNB1_total_uM=[0.,.1,.5,2.],CAS_total_uM=[0.,.1,.3,1.],Ran_total_uM=[0.,.5,2.,5.],
 NTF2_total_uM=[0.,.05,.2,1.],initial_nuclear_RanGTP_fraction=[0.,.2,.8],
 association_uM_inv_s=[.005,.05,.5],dissociation_s_inv=[.0001,.0005,.005,.05],
 Ran_release_uM_inv_s=[.02,.2,2.],CAS_assembly_uM_inv2_s=[.02,.2,2.],
 NTF2_association_uM_inv_s=[.1,1.,10.],NTF2_release_s_inv=[.01,.1,1.],
 RCC1_exchange_uM_inv_s=[.0005,.005,.05],RCC1_reverse_ratio=[.1,1.,10.,22.4,30.],
 RanGAP_s_inv=[.01,.1,1.],facilitated_permeability_s_inv=[.005,.05,.5],
 passive_TDP_permeability_s_inv=[1e-6,1e-5,1e-4],passive_Ran_permeability_s_inv=[.0001,.001,.01,.03],
 pore_load_half_uM=[1.,10.,100.],support=[0.,.25,1.,2.])

def high_nuclear_ran_scenario():
    """High nuclear RanGTP at REST-FIX-005 nucleotide and cargo inputs.

    Free Ran targets are from the HeLa calculation in Görlich 2003, Fig. 4.
    The fitted inventory includes Ran on importin beta, CAS, NTF2 and the
    XPO1 pre-ribosome complexes. The standard initializer starts carriers
    unloaded; the conditional stationary solution is in high_nuclear_ran.json.
    """
    return NuclearTransportParameters(
        Ran_total_uM=4.077243282874, NTF2_total_uM=1., competitor_total_uM=1.,
        initial_nuclear_RanGTP_fraction=1.075/4.077243282874,
        RCC1_exchange_uM_inv_s=.0002010435305622, RanGAP_s_inv=.008152528666767,
        passive_Ran_permeability_s_inv=.000003286905691276,
        provenance='U40 high_nuclear_ran [codex] 2026-12-06. Conditional fit to four '
                   'free Ran concentrations in the Gorlich 2003 HeLa calculation at '
                   'REST-FIX-005 host inputs. Includes finite receptor-bound Ran. '
                   'Pool sizes and rates are scenario assumptions for the neuron.')


def janes_transport_scenario(convention='effective'):
    """Optional reduced HeLa donor-informed proxy, NOT a fitted TDP/MN model.

    Reviewed 2026-11-21, NucCytoShuttle commit 8af3b52. The paired variants
    preserve the donor numerical k/V,P/Vcyt convention or nominal k,r*P.
    CAS pre-equilibrium scales as 1/Vn, not 1/Vn**2. RCC1 net-flux-derived
    coefficient 0.013 is not adopted: it is not a free-Ran forward constant.
    Host totals, volume, TDP passive passage and finite nucleotides stay host
    assumptions. SV40 binding used for TDP and shared alpha/beta assembly is
    explicitly a proxy, as are lumped release, NTF2 and GAP reactions. In
    particular this is not a complete reduction of the donor's NPC network.
    """
    if convention not in ('effective','nominal'):
        raise ValueError('Janes convention must be effective or nominal')
    vc,vn=1.5490053272447541,0.4490067908273968
    effective=convention=='effective'
    cyt_scale=1/vc if effective else 1.
    nuc_scale=1/vn if effective else 1.
    pscale=1/vc if effective else .45/1.55
    # Donor SV40 two-step QSSA, used only as a reduced binding scenario.
    on=.15*.0064/(.075+.0064)
    off=.00044*.075/(.075+.0064)
    return NuclearTransportParameters(
        association_uM_inv_s=on*cyt_scale,dissociation_s_inv=off*cyt_scale,
        Ran_release_uM_inv_s=.096*nuc_scale,
        CAS_assembly_uM_inv2_s=(.20833333333333337)*nuc_scale,
        NTF2_association_uM_inv_s=10.*cyt_scale,NTF2_release_s_inv=1.,
        RCC1_reverse_ratio=22.4,
        passive_Ran_permeability_s_inv=.03*pscale,
        facilitated_permeability_s_inv=.2*pscale,
        carrier_permeabilities_s_inv=tuple(p*pscale for p in (.4,.25,.2,.07,.3,.2,1.,.5)),
        provenance='U40 [codex] 2026-11-21 Janes '+convention+' reduced proxy; HeLa donor geometry for conversions, host MN geometry/pools assumed. SV40 binding is NOT TDP kinetics. CAS scaling corrected; RCC1 capacity and GAP retain host assumptions. Donor NPC and endogenous cargo not reproduced. Finite host GTP/GDP must be checked jointly; not human calibration.')

def controls(sg,supplied=None):
    a=np.c_[sg[:,:2],np.ones((len(sg),7))] if supplied is None else np.asarray(supplied,float)
    if a.ndim!=2 or len(a)!=len(sg) or a.shape[1] not in (9,12,16,17) or not np.array_equal(a[:,:2],sg[:,:2]) or not np.isfinite(a).all() or np.any(a[:,2:]<0) or np.any(a[:,2:]>2):
        raise ValueError('NCT schedule: matching start/end, seven legacy supports, optionally three passive then four carrier supports and optional empty dimer, all in [0,2]')
    if a.shape[1]==17 and np.any((a[:,13]!=1.) & (a[:,16]!=1.)):
        raise ValueError('Choose the empty importin group or empty dimer per segment')
    return a

def initialize(base,C,v):
    if len(base) not in (1600,2160):raise ValueError('Detailed transport requires coupled translation or individual RP topology')
    x=np.zeros(state_size(v));T=C*(base[6]+base[7]);x[0]=T*(1-base[320]);x[1]=T*base[320]
    for i,total in [(2,v[1]),(4,v[2]),(12,v[3]),(20,v[5])]:
        x[i]=total/(1+v[0]);x[i+1]=total*v[0]/(1+v[0])
    x[16]=v[4]*(1-v[6]);x[19]=v[4]*v[6]
    if len(v)==33:
        # Free cargo starts at equal concentrations; no hidden receptor loading.
        x[33]=v[28]/(1+v[0]);x[34]=v[28]*v[0]/(1+v[0])
    return np.r_[base,x]

@njit
def reaction(d,rate,reactants,products):
    for i in reactants:d[i]-=rate
    for i in products:d[i]+=rate

@njit
def fluxes(x,GTP,GDP,v,c):
    x=np.maximum(x,0.);d=np.zeros(state_size(v));r=v[0]
    # Shared saturable access; permeability is reciprocal, not an NPC motor.
    load=pore_load(x,r)
    gate=c[1]/(1+load/v[19])
    for j in range(2):
        vol=1. if j==0 else r
        a,b,ab,t,abt,rg,br=2+j,4+j,6+j,j,8+j,18+j,10+j
        reaction(d,v[7]*c[0]*x[a]*x[b]/vol,(a,b),(ab,))
        reaction(d,v[8]*x[ab],(ab,),(a,b))
        reaction(d,v[7]*c[0]*x[ab]*x[t]/vol,(ab,t),(abt,))
        reaction(d,v[8]*x[abt],(abt,),(ab,t))
        reaction(d,v[9]*x[rg]*x[abt]/vol,(rg,abt),(br,a,t))
        reaction(d,v[9]*x[rg]*x[ab]/vol,(rg,ab),(br,a))
        reaction(d,v[9]*x[rg]*x[b]/vol,(rg,b),(br,))
        cas,car=12+j,14+j
        reaction(d,v[10]*c[5]*x[cas]*x[a]*x[rg]/vol**2,(cas,a,rg),(car,))
        reaction(d,v[8]*x[car],(car,),(cas,a,rg))
        f,fd,rd=20+j,22+j,16+j
        reaction(d,v[11]*c[4]*x[f]*x[rd]/vol,(f,rd),(fd,))
        reaction(d,v[12]*x[fd],(fd,),(f,rd))
        if len(v)==33:
            cargo,complex_=33+j,35+j
            reaction(d,v[29]*c[0]*x[ab]*x[cargo]/vol,(ab,cargo),(complex_,))
            reaction(d,v[30]*x[complex_],(complex_,),(ab,cargo))
            reaction(d,v[9]*x[rg]*x[complex_]/vol,(rg,complex_),(br,a,cargo))
    passive_TDP=c[6]
    passive_Ran=c[6]
    passive_competitor=c[6]
    if len(c)>=10:
        passive_TDP*=c[7]
        passive_Ran*=c[8]
        passive_competitor*=c[9]
    for carrier,i in enumerate((4,6,8,10,12,14,20,22)):
        k=v[20+carrier] if len(v)>20 else v[16]
        if len(c)>=14:k*=c[CARRIER_CONTROL_INDEX[carrier]]
        if len(c)==15 and i==6:k*=c[14]
        inside=k*gate*x[i];outside=k*gate*x[i+1]/r
        reaction(d,inside,(i,),(i+1,));reaction(d,outside,(i+1,),(i,))
        if i==8:d[27]+=inside;d[28]+=outside
    if len(v)==33:
        k=v[32]*c[10] if len(c)>=14 else v[32]
        reaction(d,k*gate*x[35],(35,),(36,))
        reaction(d,k*gate*x[36]/r,(36,),(35,))
        reaction(d,v[31]*passive_competitor*x[33],(33,),(34,))
        reaction(d,v[31]*passive_competitor*x[34]/r,(34,),(33,))
    # Passive diffusion depends on concentrations, in BOTH directions.
    for i in (0,16,18):
        k=v[17] if i==0 else v[18]
        support=passive_TDP if i==0 else passive_Ran
        inside=k*support*x[i];outside=k*support*x[i+1]/r
        reaction(d,inside,(i,),(i+1,));reaction(d,outside,(i+1,),(i,))
        if i==0:d[29]+=inside;d[30]+=outside
    # Nuclear RCC1 exchanges bound nucleotide; no direct ATP hydrolysis.
    forward=v[13]*c[2]*x[17]*max(GTP,0.)
    reverse=v[13]*v[14]*c[2]*x[19]*max(GDP,0.)
    reaction(d,forward,(17,),(19,));reaction(d,reverse,(19,),(17,))
    d[24]=forward;d[25]=reverse
    # Cytoplasmic GAP + lumped RanBP-mediated receptor disassembly.
    for i in (18,10,14):
        h=v[15]*c[3]*x[i];d[26]+=h
        if i==18:reaction(d,h,(18,),(16,))
        elif i==10:reaction(d,h,(10,),(4,16))
        else:reaction(d,h,(14,),(12,2,16))
    return d

@njit
def finish(z,old,C,v,ctl,offset):
    size=state_size(v);x=np.maximum(z[offset:offset+size],0.)
    d=fluxes(x,z[499],z[500],v,ctl)
    # Host gross production plus any net return from other full-length pools.
    total=C*max(z[6]+z[7],0.);dt=C*(old[6]+old[7])
    # 47 counts return of ALL forms. One shared first-order coefficient
    # acts on all eight aggregate pools. Only U and P are intact.
    # Reconstruct their gross return for partitioning. Host 6:8 already
    # contains this term, and 18 is exclusively new protein synthesis.
    returned=0.
    if old[47]>0.:
        intact_ag=z[37]+z[38]+z[41]+z[42]
        total_ag=intact_ag+z[39]+z[40]+z[43]+z[44]
        if total_ag>0.:
            returned=old[47]*min(1.,max(0.,intact_ag/total_ag))
    supply=max(C*(old[18]+returned),dt,0.);loss=supply-dt
    amount=x[0]+x[1]+x[8]+x[9]
    for i in (0,1,8,9):
        q=loss*x[i]/amount if amount>0 else 0.
        d[i]-=q
        if i==8:d[6]+=q
        if i==9:d[7]+=q
    d[0]+=supply;d[31]=loss;d[32]=supply
    out=np.zeros(offset+size);out[:offset]=old
    out[offset:]=d
    exchange=d[24]-d[25];out[499]-=exchange;out[500]+=exchange
    # Only replacement of old fraction ODE: quotient rule, no second TDP pool.
    f=z[320]
    out[320]=(d[1]+d[9]-f*dt)/total if total>1e-20 else 0.
    return out

def checks(z,base,C,offset,v=None,*,removed_kpnb1_uM=0.):
    size=SIZE if v is None else state_size(v)
    x=z[:,offset:offset+size];b=base[offset:offset+size];delta=x-b
    err=lambda a:float(np.max(np.abs(a)))
    result={'nct_nonnegative':float(max(0.,-x.min())),
      'nct_TDP_projection':err(x[:,GROUPS['TDP']].sum(1)-C*(z[:,6]+z[:,7])),
      'nct_nuclear_projection':err(x[:,1]+x[:,9]-z[:,320]*C*(z[:,6]+z[:,7])),
      'nct_TDP_lineage':err(delta[:,GROUPS['TDP']].sum(1)+delta[:,31]-delta[:,32]),
      'nct_bound_GTP':err(delta[:,GBOUND].sum(1)-delta[:,24]+delta[:,25]+delta[:,26]),
      'nct_nuclear_fraction_bounds':float(max(0.,-z[:,320].min(),z[:,320].max()-1))}
    for name,ids in GROUPS.items():
        if name!='TDP':
            use=ids+[35,36] if size>SIZE and name in ('KPNA','KPNB1') else ids
            result['nct_conserved_'+name]=err(delta[:,use].sum(1) + (removed_kpnb1_uM if name=='KPNB1' else 0.))
    if size>SIZE:result['nct_conserved_competitor']=err(delta[:,33:37].sum(1))
    return result

def revise_somatic_checks(ch,z,base,offset):
    # Existing ledger already includes local translation/ISR exchanges. Add the
    # new exchange debit with sign BEFORE taking an absolute error, via a view.
    zz=z.copy();bb=base.copy()
    zz[:,499]+=z[:,offset+24]-z[:,offset+25]
    zz[:,500]-=z[:,offset+24]-z[:,offset+25]
    bb[499]+=base[offset+24]-base[offset+25]
    bb[500]-=base[offset+24]-base[offset+25]
    return zz,bb

def observe(z,v,offset,parameters,extra_pore_load=None):
    x=z[:,offset:offset+state_size(v)];r=v[0]
    def ratio(n,c):return np.divide(n/r,c,out=np.full_like(n,np.nan),where=c>0)
    load=sum(x[:,i]+x[:,i+1]/r for i in (4,6,8,10,12,14,20,22))
    if len(v)==33:load+=x[:,35]+x[:,36]/r
    # [claude] 2026-12-13, N07.2.1, proposal. Total occupancy as the common pore gate sees it:
    # own load clipped at zero like pore_load(), plus the RNA/RP/pre-ribosome load from the host.
    xp=np.maximum(x,0.);own=sum(xp[:,i]+xp[:,i+1]/r for i in (4,6,8,10,12,14,20,22))
    if len(v)==33:own=own+xp[:,35]+xp[:,36]/r
    extra=total=None
    if extra_pore_load is not None:
        extra=np.asarray(extra_pore_load,float)
        if extra.shape!=own.shape or not np.isfinite(extra).all() or np.any(extra<0):raise ValueError('Invalid extra pore load')
        total=(own+extra)/(v[19]+own+extra)
    return dict(species=SPECIES,pools_cyt_equivalent_uM=x[:,:24],counters=x[:,24:33],
      counter_names=COUNTERS,nuclear_TDP_fraction=z[:,320],
      TDP_concentration_N_over_C=ratio(x[:,1]+x[:,9],x[:,0]+x[:,8]),
      free_RanGTP_N_over_C=ratio(x[:,19],x[:,18]),
      carrier_species=CARRIER_SPECIES,
      effective_carrier_permeabilities_s_inv=(v[20:28] if len(v)>20 else np.full(8,v[16])),
      scalar_facilitated_permeability_active=parameters.carrier_permeabilities_s_inv is None,
      competitor=(dict(species=COMPETITOR_SPECIES,pools_cyt_equivalent_uM=x[:,33:37],
          effective_parameters=dict(zip(COMPETITOR_FIELDS,v[28:33])),
          scope='Closed aggregate classical-NLS cargo; excludes modeled RP/RNA cargo. Scenario only; no RNA retention or fitted total.') if len(v)==33 else None),
      pore_occupancy_fraction=load/(v[19]+load),parameters=parameter_record(parameters),
      pore_occupancy_nct_cargo_only_fraction=load/(v[19]+load),pore_occupancy_total_fraction=total,
      pore_load_cyt_equivalent_uM=dict(nct_cargo=own,rna_rp_preribosome=extra),
      pore_occupancy_note='pore_occupancy_fraction is the earlier name of the NCT-cargo-only value, as if no RNA, RP or pre-ribosome load were present. pore_occupancy_total_fraction uses the same sum as the common pore gate; it is None when the caller supplies no extra load.',
      scope='Finite KPNA/KPNB1/CAS/NTF2 and Ran pools; reversible pore passage with shared algebraic saturation. RCC1 exchanges shared GTP/GDP; cytoplasmic GAP/RanBP hydrolyzes bound GTP; existing NDPK is the sole recharge/ATP owner. TDP partitions existing U+P; uniform loss and equal nuclear functionality retained. No XPO1-TDP export, RNA retention, individual NUP turnover, RCC1 sequestration, all cargo competition or human MN calibration.')
