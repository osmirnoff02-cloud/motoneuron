"""[codex] 2026-11-28. Opt-in N06.2.3 v3 adapter for the shared carbon owner.

Biochemical contract: redox_contract.py (Claude, 2026-11-28).
This adapter preserves parent offsets (including mitochondrial resources),
appends 12 states, and replaces source owners without adding ATP/O2 pools.
Only conserving initial pools and zero parallel-activation exponent supported.
The frozen-gate diagnostic is deliberately not a production parameter.
"""
from dataclasses import dataclass, field, asdict, fields
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'neuron-model'))
from model_contracts import load_module
D=Path(__file__).resolve().parent.parent
C=load_module(D/'2026-11-15-carbon-coupling/coupling.py','_stable_carbon_coupling15')
R=load_module(D/'2026-11-28-redox-proton-v3/redox_contract.py','_redox28_claude_contract')

@dataclass(frozen=True)
class RedoxV3Parameters:
    parent: object
    redox_v3_parameters: object=field(default_factory=R.RedoxParameters)
    redox_v3_enabled: bool=True

    def __getattr__(self,name):
        return getattr(self.parent,name)

    def validate(self):
        self.parent.validate()
        if not isinstance(self.redox_v3_enabled,bool): raise ValueError('Boolean redox flag required')
        if not getattr(self.parent,'carbon_enabled',False): raise ValueError('Finite carbon required')
        if getattr(self.parent,'hk_gly_enabled',False):
            # Some mitochondrial parent validators deliberately inspect only carbon fields.
            names={f.name for f in fields(C.SplitHKCarbonCouplingParameters)}
            C.SplitHKCarbonCouplingParameters(**{n:getattr(self.parent,n) for n in names}).validate()
        p=self.redox_v3_parameters
        if not isinstance(p,R.RedoxParameters): raise ValueError('Explicit redox contract parameters required')
        p.validate()
        vals=[getattr(p,f.name) for f in fields(p) if f.name not in ('name','pools')]
        if not np.isfinite(vals).all(): raise ValueError('Finite redox numbers required')
        for n in ('N_cyto_uM','mito_pool_total_uM','volume_ratio','K_LDH','Km_pyruvate_uM',
                  'K_NAD_mito_uM','K_pool_ETC_uM','K_NAD_glycolysis_uM'):
            if getattr(p,n)<=0: raise ValueError('Positive '+n+' required; gate-off is diagnostic only')
        if p.pools!='conserving': raise ValueError('Donor inventory is a separate initial model, unsupported here')
        if p.pairs_per_pyruvate!=5.: raise ValueError('This migration/normalization requires five pairs per pyruvate')
        if p.supply_activation!=0.: raise ValueError('Parallel activation is not yet connected to a verified host ADP drive')

def parent_module(p):
    if hasattr(p,'mito_resources'):
        return load_module(D/'2026-11-21-mito-resource-review/resources.py','_stable_mito_resources21')
    if hasattr(p,'mito_enabled'):
        return load_module(D/'2026-11-21-mito-integration/coupling.py','_stable_mito_integration21')
    if isinstance(p,C.CarbonCouplingParameters): return C
    raise ValueError('Unsupported redox parent')

def bind(p):
    p.validate()
    return Adapter(parent_module(p.parent))

class Adapter:
    def __init__(self,parent):
        self.parent=parent
        self.NAMES=parent.NAMES+R.NAMES
        self.NS=len(self.NAMES)
        self.check_view=parent.check_view
        self.somatic_check_view=parent.somatic_check_view

    def prepare(self,base,p,*args,**kwargs):
        p.validate()
        z,ctx,report=self.parent.prepare(base,p.parent,*args,**kwargs)
        cq=ctx[5]; off=len(base); n=len(z); b=off+C.A.NS
        kk=np.array([R.constants(c[0],c[3],c[26],p.redox_v3_parameters,c[7],c[22]) for c in cq[:2]])
        if not np.isfinite(kk).all(): raise ValueError('Invalid normalized redox constants')
        out=np.r_[z,np.zeros(R.NEW_STATES)]
        transfers=[]
        for j,k in enumerate(kk):
            t=R.transfer(k,z[b+8+j]);transfers.append(t)
            if p.redox_v3_enabled:
                out[b+8+j]=0.
                out[n+4*j:n+4*j+4]=[t[x] for x in ('pyruvate','lactate','cyto_NADH','mito_pool')]
        config=dict(enabled=p.redox_v3_enabled,parameters=asdict(p.redox_v3_parameters),
            constants=kk.tolist(),constant_columns=R.CONSTANT_NAMES,offset=n,
            schema_version=3,construction_transfer=transfers,parent_schema=report['schema_key'],
            scope='Conserving conditional model. Mito pool is effective, NOT measured NADH. Terminal unchanged.',
            checks_interval='Carbon/C3/pairs can span conserving migration; individual pools use the first post-migration row.',
            limits='No parallel activation or donor-inventory migration. Off at construction is exact; dynamic collapse must conserve pairs.')
        report=dict(report,count=self.NS,schema_key=report['schema_key']+'_redox28',redox_v3=config)
        rc=dict(enabled=p.redox_v3_enabled,k=kk,parent_context=ctx,parent_size=n,carbon_start=b)
        # Keep the parent's accounting vector last, as required by the host.
        return out,(*ctx[:-1],rc,ctx[-1]),report

    def finish(self,z,old,off,*args,**kwargs):
        controls=args[-1]; rc=args[-3]; ctx=rc['parent_context']; n=rc['parent_size']; b=rc['carbon_start']
        out=np.zeros(len(z))
        if not rc['enabled']:
            out[:n]=self.parent.finish(z[:n],old[:n],off,*ctx,controls,**kwargs)
            return out
        # Evaluate parent owners at a unit carbon substrate factor. This temporary
        # evaluation view is never stored or passed to accounting/observers.
        shadow=z[:n].copy(); cq=ctx[5]
        shadow[b+8:b+10]=cq[:2,7]
        out[:n]=self.parent.finish(shadow,old[:n],off,*ctx,controls,**kwargs)
        for j,k in enumerate(rc['k']):
            led=b+11+8*j; ai=120 if j==0 else 136; gi=b+6 if j==0 else off+47; ib=247+10*j
            gly0=out[led+3]; h0=out[ib+2]
            gate,gly,ldh,export,shuttle,oxid,substrate=R.fluxes(k,gly0,*z[n+4*j:n+4*j+4])
            pumped=h0*substrate
            dg=gly-gly0; dh=pumped-h0
            out[ai]+=3*dg;out[ai+1]-=3*dg
            out[124 if j==0 else 149]=3*gly
            out[gi]-=dg/k[R.K_W]
            if j==1: out[off+50]+=dg/k[R.K_W]
            out[ib]+=dh;out[ib+1]-=dh/cq[j,22]
            out[ib+2]=pumped;out[ib+3]=pumped/cq[j,22]
            out[b+8+j]=0.
            out[led+3:led+6]=[gly,oxid,export];out[led+7]=pumped
            out[n+4*j:n+4*j+4]=R.derivatives(k,gly,ldh,export,shuttle,oxid,pumped)
            out[n+8+2*j:n+10+2*j]=[ldh,shuttle]
        return out

    def checks(self,z,base,off,context):
        rc=context[-2];ctx=rc['parent_context'];n=rc['parent_size'];b=rc['carbon_start']
        view=z[:,:n].copy();initial=base[:n].copy()
        if not rc['enabled']: return self.parent.checks(view,initial,off,ctx)
        for j in range(2):
            view[:,b+8+j]+=z[:,n+4*j]+z[:,n+4*j+1]
            initial[b+8+j]+=base[n+4*j]+base[n+4*j+1]
        checks=self.parent.checks(view,initial,off,ctx)
        d=z-z[:1]
        for j,k in enumerate(rc['k']):
            side=R.SIDES[j];led=b+11+8*j;pn=n+4*j;ln=n+8+2*j
            checks.pop('carbon_'+side+'_ETC_fuel',None)
            increments=dict(C3=d[:,b+8+j],pyruvate=d[:,pn],lactate=d[:,pn+1],cyto_NADH=d[:,pn+2],mito_pool=d[:,pn+3],
                glycolysis_C6=d[:,led+3],oxidized_C3=d[:,led+4],exported_C3=d[:,led+5],
                LDH_net=d[:,ln],shuttle_pairs=d[:,ln+1],ETC_protons=d[:,led+7])
            for name,value in R.identities(k,increments).items():
                if name.startswith('legacy_'): continue
                checks['redox28_'+side+'_'+name]=float(np.max(abs(value)))
            checks['redox28_'+side+'_bounds_uM']=R.bounds_violation(k,*[z[:,pn+i] for i in range(4)])
            checks['redox28_'+side+'_old_C3_nonzero_uM']=float(np.max(abs(z[:,b+8+j])))
        return checks

    def observe(self,z,base,off,context):
        rc=context[-2];n=rc['parent_size'];b=rc['carbon_start']
        out=self.parent.observe(z[:,:n],base[:n],off,rc['parent_context'])
        obs=dict(enabled=rc['enabled'],definitions=R.OBSERVERS,sides={})
        for j,k in enumerate(rc['k']):
            p,l,c,m=[z[:,n+4*j+i] for i in range(4)]
            obs['sides'][R.SIDES[j]]=dict(pyruvate_uM=p,lactate_uM=l,cyto_NADH_uM=c,
                mito_reducing_equivalents_effective_uM=m,mito_pool_fraction=m/k[R.K_NM],
                C3_equivalents_uM=z[:,b+8+j]+p+l,
                cyto_NAD_gate=np.array([R.fluxes(k,1.,0.,0.,x,0.)[0] for x in c]))
        out['redox_v3']=obs
        return out

def transfer_state(state,context):
    """Explicit migration into a prepared adapter, preserving parent states/ledgers except the old C3 stores."""
    rc=context[-2];n=rc['parent_size'];b=rc['carbon_start'];state=np.asarray(state,float)
    if state.shape!=(n,) or not np.isfinite(state).all():raise ValueError('Finite parent state required; do not migrate an already extended state')
    out=np.r_[state,np.zeros(R.NEW_STATES)];report=[]
    for j,k in enumerate(rc['k']):
        c3=float(state[b+8+j])
        if c3<0:raise ValueError('Negative C3 cannot be silently clipped during migration')
        t=R.transfer(k,c3)
        if rc['enabled']:
            out[b+8+j]=0.
            out[n+4*j:n+4*j+4]=[t[x] for x in ('pyruvate','lactate','cyto_NADH','mito_pool')]
        before=R.stores(k,c3,0.,0.,0.,0.)
        after=R.stores(k,out[b+8+j],*out[n+4*j:n+4*j+4])
        report.append(dict(side=R.SIDES[j],before=before,after=after,scale=t['scale']))
        if not np.allclose(before,after,rtol=1e-13,atol=1e-12):raise ValueError('Migration failed store conservation')
    return out,report

def collapse_state(state,context):
    """Strict reverse mapping: reject information loss in reducing pairs after dynamics."""
    rc=context[-2];n=rc['parent_size'];b=rc['carbon_start'];state=np.asarray(state,float)
    if state.shape!=(n+R.NEW_STATES,) or not np.isfinite(state).all():raise ValueError('Finite extended state required')
    out=state[:n].copy()
    for j,k in enumerate(rc['k']):
        pools=state[n+4*j:n+4*j+4]
        if R.bounds_violation(k,*pools)>0 or state[b+8+j]<0:raise ValueError('Invalid pools')
        t=R.switch_off(k,state[b+8+j],*pools)
        if abs(t['reducing_pairs_not_representable_uM'])>1e-10:
            raise ValueError('Cannot collapse into legacy C3 without losing reducing pairs; retain extended state')
        out[b+8+j]=t['C3']
    return out
