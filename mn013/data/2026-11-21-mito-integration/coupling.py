"""Codex 2026-11-21. Optional N06.2.4 shared-resource mitochondrial adapter.

Renewal equations attributed to mito_renewal.py. This adapter owns only
new mitochondrial protein material, not the existing TDP/STMN2/RP/KCNQ/PKN
inventories. Fast tRNA charging costs 2 ATP equivalents/residue; 2 GTP are
debited from actual guanylate pools, whose existing NDPK pays recharge once.
Terminal guanylates and returned AA use the adjacent process pool (scenario).
No extra ATP source: functional mass scales the existing carbon-limited ETC.
"""
from dataclasses import dataclass,field,asdict,replace
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'neuron-model'))
from model_contracts import load_module
D=Path(__file__).resolve().parent.parent
C=load_module(D/'2026-11-15-carbon-coupling/coupling.py','_stable_carbon_coupling15')
M=load_module(D/'2026-11-21-mitochondria-renewal/mito_renewal.py','_mito_renewal21_source')
K=load_module(Path(__file__).resolve().parent/'compiled_rates.py','_mito_renewal21_compiled')
KERNEL,KERNEL_SOURCE=K.build(M)
RATE_NAMES=('biogenesis_request','biogenesis','proteolysis','aa_return','lysosome_delivery','ATP_request','GTP_request','damage','engulfment')

def evaluated(y,inp,grant,mp,mr,mc):
 if mc.get('python_reference',False):
  f=M.flows(y,inp,grant,mp,mr);f['_packed']=M.pack(f);return f
 d,v=KERNEL(y,inp.arrays(),grant,*mc['compiled_parameters'])
 return dict(zip(RATE_NAMES,v),d=d[:M.NSTATE],_packed=d)
SIDES=M.SIDES
# Separate labelled peptide/free-AA queues, not duplicated cytosolic AA pools.
POOL_NAMES=tuple('mito_'+s+'_'+n for n in ('lysosomal_peptides_zmol','lysosomal_free_AA_zmol') for s in SIDES)
LEDGERS=('AA_net_soma_uM','AA_net_process_uM','GTP_soma_uM','GTP_process_uM',
 'ATP_soma_uM','ATP_process_uM','ATP_terminal_uM','returned_AA_zmol','unrecovered_AA_zmol',
 'translated_AA_zmol','translation_ATP_zmol','translation_GTP_zmol','services_ATP_zmol','dynamics_GTP_zmol')
NAMES=C.NAMES+M.NAMES+POOL_NAMES+tuple('mito_host_'+s for s in LEDGERS)
NS=len(NAMES); HOST_START=M.NTOTAL+6
RANGES=dict(mito_mass_scale=[.25,1.,2.],mito_AA_half_uM=[10.,100.,500.],
 mito_GTP_half_uM=[5.,50.,200.],mito_resource_floor_time_s=[1.,10.,60.],
 mito_lysosomal_export_ATP_per_AA=[0.,.1,1.])

@dataclass(frozen=True)
class MitoCarbonParameters(C.CarbonCouplingParameters):
 mito_enabled:bool=True
 mito_parameters:object=field(default_factory=lambda:M.MitoRenewalParameters(
     local_biogenesis_fraction=(1.,.1,0.),translation_ATP_per_residue=2.))
 mito_mass_scale:float=1.
 mito_AA_half_uM:float=100.
 mito_GTP_half_uM:float=50.
 mito_resource_floor_time_s:float=10.
 mito_lysosomal_export_ATP_per_AA:float=.1
 def validate(self):
  # Parent inspects every dataclass field as a scalar; give it only its fields.
  C.CarbonCouplingParameters(**{k:getattr(self,k) for k in C.CarbonCouplingParameters.__dataclass_fields__}).validate()
  self.mito_parameters.check()
  if self.mito_parameters.enabled is not True:raise ValueError('Use mito_enabled=False for the coupled branch; donor-only enabled flag is unsupported')
  if not isinstance(self.mito_enabled,bool):raise ValueError('mito_enabled must be bool')
  vals=[self.mito_mass_scale,self.mito_AA_half_uM,self.mito_GTP_half_uM,self.mito_resource_floor_time_s]
  if not np.isfinite(vals).all() or min(vals)<=0:raise ValueError('Positive finite mito scales required')
  if not np.isfinite(self.mito_lysosomal_export_ATP_per_AA) or self.mito_lysosomal_export_ATP_per_AA<0:raise ValueError('Export price')
  if tuple(self.mito_parameters.local_biogenesis_fraction)[2]!=0:raise ValueError('No terminal translation owner: route terminal proteins through soma/process')
  if self.mito_parameters.translation_ATP_per_residue!=2. or self.mito_parameters.translation_GTP_per_residue!=2.:raise ValueError('Host charging convention requires 2 ATP equivalents + 2 GTP/residue')

def prepare(base,p,water_ratio,soma_process_ratio=1.,soma_water_ratio=1.,*,host_geometry=None,host_recycling=None,host_calcium_rest_uM=None):
 p.validate()
 if host_geometry is None or host_recycling is None or host_calcium_rest_uM is None:raise ValueError('Explicit host geometry/recycling/Ca baseline required')
 vr=np.asarray(host_geometry[:3],float); length=float(host_geometry[3])
 if min(vr)<=0 or length<=0:raise ValueError('Invalid host geometry')
 z,cc,cfg=C.prepare(base,p,water_ratio,soma_process_ratio,soma_water_ratio)
 mp=replace(p.mito_parameters,volume_um3=tuple(vr*np.array([soma_water_ratio,water_ratio,1.])),
  process_length_um=length,organelle_target=tuple(np.asarray(p.mito_parameters.organelle_target)*p.mito_mass_scale))
 # [claude] 2026-11-28 candidate (M2): optional explicit reference closure; absent -> legacy path unchanged.
 rc=getattr(p,'mito_reference_closure',None)
 rest=None if rc is None or rc.rest_calcium_uM is None else replace(M.REST,calcium_uM=tuple(float(x) for x in rc.rest_calcium_uM))
 # [codex] 2026-12-13 rest-start part 2 r2 based on Claude (R4): optional rest ATP of the renewal block from the host origin, three compartments (slots 120, 136, 282).
 # Without a closure, or with a closure that has no rest_ATP_source, the module default M.REST.ATP_uM stays. The calcium choice
 # above and the kinetic scalar ATP_reference_uM of the renewal parameters are not touched.
 rest_atp=None
 if getattr(rc,'rest_ATP_source','')=='host_origin':
  rest_atp=tuple(float(x) for x in np.asarray(base,float)[[120,136,282]])
  if not np.isfinite(rest_atp).all() or min(rest_atp)<=0:raise ValueError('Positive finite host ATP required for the mitochondrial rest input')
  rest=replace(M.REST if rest is None else rest,ATP_uM=rest_atp)
 mr=M.prepare(mp,rest=rest)
 if not mr.feasible:raise ValueError('Mito reference is infeasible')
 q=np.zeros(6+len(LEDGERS))  # no invented pre-existing AA return inventory
 z=np.r_[z,M.initial_state(mr),q]
 mc=dict(p=mp,ref=mr,vr=vr,enabled=p.mito_enabled,compiled_parameters=K.prepare(M,mp,mr),Ca0=float(host_calcium_rest_uM),
  AAhalf=p.mito_AA_half_uM,Ghalf=p.mito_GTP_half_uM,tau=p.mito_resource_floor_time_s,
  export_price=p.mito_lysosomal_export_ATP_per_AA,recycling=np.asarray(host_recycling,float),
  ATP0=base[[120,136,282]].copy(),G0=base[[499,576]].copy(),
  AA0=np.r_[base[497]/20.,base[745:765].min()],
  ribo0=np.maximum([min(base[330:332]),min(base[564:566])],1e-30),
  control0=base[[72,68]].copy(),oxidant0=float(base[0]),
  OXref=np.r_[p.reference_ETC_H_uM_s,p.reference_terminal_OX_uM_s] if rc is None or rc.etc_request_reference is None else np.asarray(rc.etc_request_reference,float).copy(),
  host_capacity_multiplier=np.ones(3) if rc is None else np.asarray(rc.host_capacity_multiplier,float).copy(),reference_closure=rc)
 cfg.update(count=NS,schema_key='shared_mito21',mitochondria=dict(parameters=asdict(mp),host_parameters={k:getattr(p,k) for k in RANGES},
  enabled=p.mito_enabled,reference=asdict(mr),reference_volumes_um3=vr.tolist(),
  offset=len(base)+C.NS,host_ledger_offset=len(base)+C.NS+HOST_START,host_calcium_rest_uM=float(host_calcium_rest_uM),
  ownership='New mitochondrial protein mass; 2ATP equivalents + 2GTP/residue once. Existing NDPK owns GTP recharge. Existing carbon-limited ETC capacity only; no duplicate ATP/AA/GTP stock.',
  limits='Protein half-life-to-mass closure; uniform20-AA recipe; coarse free-ribosome support, no explicit nascent mitochondrial chains; terminal guanylates/AA use adjacent process; protein mass excludes lipids/mtDNA; no healthy human calibration. Generic background ATP overlap is unknown, not subtracted by fitting.'))
 y0=M.initial_state(mr)
 f0=evaluated(y0,M.REST if rest is None else rest,M.FULL_GRANT,mp,mr,mc)
 loss0=loss_per_mass(y0,f0)
 if not np.isfinite(loss0) or loss0<=0:raise ValueError('No reference removal')
 mc.update(rest_loss_s=loss0,loss_response=1.0)
 cfg['mitochondria']['loss_feedback']=dict(reference_per_s=loss0,gain=mc['loss_response'],scope='MN01.3-R2 coupled; P + engulfment per total residue; no human fit')
 if hasattr(p,'mito_turnover_source'):
  turnover=load_module(D/'2026-11-30-fornasiero-model-integration/turnover.py','_fornasiero_turnover30')
  cfg['mitochondria']['turnover_evidence']=turnover.source_record(p.mito_turnover_source)
 if rc is not None:
  cfg['mitochondria']['reference_closure']=dict(closure=asdict(rc),ETC_request_reference_used=mc['OXref'].tolist(),
   adapter_default_ETC_request=np.r_[p.reference_ETC_H_uM_s,p.reference_terminal_OX_uM_s].tolist(),
   module_default_rest_calcium_uM=list(M.REST.calcium_uM),host_calcium_rest_uM=float(host_calcium_rest_uM),
   note='Explicit frozen block reference (candidate M2). The damage input stays the legacy ETC request before finite-carbon and functional-mass limits.')
  if rest_atp is not None:cfg['mitochondria']['reference_closure'].update(rest_ATP_source='host_origin',rest_ATP_uM_used=list(rest_atp),module_default_rest_ATP_uM=list(M.REST.ATP_uM),
   rest_ATP_note='[codex] 2026-12-13 rest-start part 2 r2 based on Claude (R4): rest input of the renewal block taken from the host ATP at the construction origin; ATP_reference_uM stays the kinetic normalisation of the energy gate.')
 # Last vector remains the legacy AA accounting context for host check_view.
 return z,(*cc[:-1],mc,cc[-1]),cfg

def sat(x,k):
 x=np.maximum(x,0.);return x/(k+x)

def loss_per_mass(y,f):
 # Include the sequestered inventory A only in the denominator.
 mass=float(y[:21].reshape(3,7)[:,:5].sum())
 if mass<=0: return 0.
 return float(f['proteolysis'].sum()+f['engulfment'].sum())/mass

def compensated_drive(y,f,mp,mc):
 # Replace only the derivative of the delayed signal. No direct mass source.
 tau=mp.biogenesis_lag_h*M.HOUR
 prior=float(f['d'][21])
 gain=mc['loss_response']
 if not gain:return prior
 loss=loss_per_mass(y,f)
 change=(loss-mc['rest_loss_s'])/mc['rest_loss_s']
 if change==0.:return prior
 B=max(0.,y[21])
 target=min(mp.biogenesis_max_drive,max(0.,B+tau*prior+gain*change))
 return (target-B)/tau

def calculate(z,old,off,mc,controls):
 b=off+C.NS;mp=mc['p'];mr=mc['ref'];vr=mc['vr']; y=z[b:b+M.NTOTAL]
 if not mc['enabled']:
  return None
 at=np.maximum(z[[120,136,282]],0.);gu=np.maximum(z[[499,576]],0.)
 aa=np.array([max(z[497],0.)/20.,max(z[745:765].min(),0.)])
 ag=np.minimum(1.,sat(aa,mc['AAhalf'])/sat(mc['AA0'],mc['AAhalf']))
 gg=np.minimum(1.,sat(gu,mc['Ghalf'])/sat(mc['G0'],mc['Ghalf']))
 rib=np.maximum([min(z[330:332]),min(z[564:566])],0.)
 rg=np.minimum(1.,rib/mc['ribo0'])
 grant=np.r_[ag*gg*rg,0.]
 # Host stores Ca EXCESS, including negative increments; add its actual rest.
 calcium=np.maximum(z[[0,134,275]]+mc['Ca0'],0.)
 lys=max(z[72],0.)*max(z[68],0.)/max(np.prod(mc['control0']),1e-30)
 # Oxidant is the declared common protocol input; no fabricated ROS amount.
 # v3 damage-drive assumption: legacy ETC request, before finite-carbon
 # and functional-mass limits. This is not the final observed respiratory flux.
 inp=M.Inputs(ATP_uM=at,oxidative_load=np.repeat(max(controls[1],0.),3),
  respiratory_flux=np.maximum(old[[249,259,302]],0.)/mc['OXref'],calcium_uM=calcium,
  energy_stress=np.maximum(mc['ATP0']/np.maximum(at,1e-12)-1.,0.),
  lysosome_support=np.repeat(min(1.,lys),3),gtp_support=np.r_[gg,gg[1]])
 f=evaluated(np.maximum(y,0.),inp,grant,mp,mr,mc)
 # Limit only new synthesis locally. Never slow damage or transport in a remote
 # compartment merely because another compartment has exhausted its AA pool.
 for j in range(2):
  requested=f['biogenesis'][j]/vr[j]
  if requested>0:
   available=min(20*aa[j],gu[j]/2.,at[j]/(2.+mp.import_ATP_per_residue))
   grant[j]*=min(1.,available/(mc['tau']*requested))
 f=evaluated(np.maximum(y,0.),inp,grant,mp,mr,mc)
 f['d'][21]=f['_packed'][21]=compensated_drive(y,f,mp,mc)
 q=np.maximum(z[b+M.NTOTAL:b+M.NTOTAL+6],0.)
 nrv=mc['recycling'];en=np.minimum(1.,M.energy_gate(mp,at))
 hydro=q[:3]/nrv[0]*min(1.,lys)*en
 release=q[3:]/nrv[1]*en
 bio=f['biogenesis'];service=f['ATP_request']+mc['export_price']*release
 cost=service+2*bio;gt=f['GTP_request']+2*bio
 return f,hydro,release,service,cost,gt,1.

def finish(z,old,off,ref,q,h0,share,nq,cq,mc,v,controls):
 b=off+C.NS; original=old[:b].copy()
 if not mc['enabled']:
  out=np.zeros(len(z));out[:b]=C.finish(z[:b],original,off,ref,q,h0,share,nq,cq,v,controls);return out
 y=np.maximum(z[b:b+M.NTOTAL],0.);mp=mc['p'];mr=mc['ref'];vr=mc['vr']
 H,Dm,*_=M._split(y);cap=np.maximum(M.functional(mp,H,Dm)[0]/np.asarray(mr.functional_ref),0.)*mc['host_capacity_multiplier']
 for j in range(2):
  i=247+10*j;dh=original[i+2]*(cap[j]-1.)
  original[i]+=dh;original[i+1]-=dh/cq[j,22];original[i+2]+=dh;original[i+3]+=dh/cq[j,22]
 dox=original[302]*(cap[2]-1.)
 original[282]+=dox;original[283]-=dox;original[288]+=dox;original[302]+=dox
 out=np.zeros(len(z));out[:b]=C.finish(z[:b],original,off,ref,q,h0,share,nq,cq,v,controls)
 f,hydro,release,service,cost,gt,fac=calculate(z,old,off,mc,controls)
 out[b:b+M.NTOTAL]=fac*f['_packed']
 # The regulatory drive is not a mass/energy flow and retains its lag.
 out[b+21]=f['d'][21]
 nrv=mc['recycling'];hydro*=fac;release*=fac;cost*=fac;gt*=fac;service*=fac
 bio=f['biogenesis']*fac;ret=f['aa_return']*fac;delivery=f['lysosome_delivery']*fac
 out[b+M.NTOTAL:b+M.NTOTAL+3]=delivery-hydro
 out[b+M.NTOTAL+3:b+M.NTOTAL+6]=nrv[2]*hydro-release
 returned=ret+release
 net=np.array([(returned[0]-bio[0])/vr[0],(returned[1]+returned[2]-bio[1])/vr[1]])
 gspent=np.array([gt[0]/vr[0],(gt[1]+gt[2])/vr[1]])
 out[497]+=net[0];out[574]+=net[1];out[745:765]+=net[1]/20.
 out[[499,576]]-=gspent;out[[500,577]]+=gspent
 for j,ai in enumerate((120,136,282)):
  out[ai]-=cost[j]/vr[j];out[ai+1]+=cost[j]/vr[j]
  out[(125,150,289)[j]]+=cost[j]/vr[j]
 lost=(1-mp.proteolysis_aa_yield)*f['proteolysis'].sum()*fac+(1-nrv[2])*hydro.sum()
 out[b+HOST_START:]=np.r_[net,gspent,cost/vr,returned.sum(),lost,bio.sum(),2*bio.sum(),2*bio.sum(),service.sum(),f['GTP_request'].sum()*fac]
 return out

def _account(a,off):
 k=off+C.NS+HOST_START
 a[...,497]-=a[...,k];a[...,574]-=a[...,k+1];a[...,745:765]-=a[...,k+1,None]/20.
 a[...,499]+=a[...,k+2];a[...,500]-=a[...,k+2]
 a[...,576]+=a[...,k+3];a[...,577]-=a[...,k+3]
 return a

def check_view(z,base,off,v):
 zz,bb=C.check_view(z,base,off,v);return _account(zz,off),_account(bb,off)
def somatic_check_view(z,base,off):
 zz,bb=C.somatic_check_view(z,base,off);return _account(zz,off),_account(bb,off)
def checks(z,base,off,context):
 *first,mc,v=context;b=off+C.NS;k=b+HOST_START;vr=mc['vr']
 out=C.checks(z[:,:b],base[:b],off,(*first,v));d=z-base
 mass=d[:,b:b+21].reshape(-1,3,7)[:,:,:5].sum(axis=(1,2))+d[:,b+M.NTOTAL:b+M.NTOTAL+6].sum(1)
 err=lambda x:float(np.max(abs(x)))
 out.update(mito_mass_residue_balance=err(mass-d[:,k+9]+d[:,k+7]+d[:,k+8]),
  mito_AA_resource_balance=err(d[:,k]*vr[0]+d[:,k+1]*vr[1]-d[:,k+7]+d[:,k+9]),
  mito_ATP_single_payment=err(d[:,k+4:k+7]@vr-d[:,k+10]-d[:,k+12]),
  mito_GTP_single_payment=err(d[:,k+2]*vr[0]+d[:,k+3]*vr[1]-d[:,k+11]-d[:,k+13]),
  mito_nonnegative=float(max(0.,-z[:,b:b+M.NSTATE].min(),-z[:,b+M.NTOTAL:b+M.NTOTAL+6].min())))
 return out
def observe(z,base,off,context):
 *first,mc,v=context;b=off+C.NS
 out=C.observe(z[:,:b],base[:b],off,(*first,v))
 a=z[:,b:b+21].reshape(-1,3,7);H=a[:,:,0];Dm=a[:,:,1]
 out['mitochondrial_renewal']=dict(capacity=M.functional(mc['p'],H,Dm)[0]/np.asarray(mc['ref'].functional_ref),
  mass_zmol=a[:,:,:5].sum(2),damage_fraction=Dm/np.maximum(H+Dm,1e-30),
  ledgers=z[:,b+HOST_START:]-base[b+HOST_START:],ledger_names=LEDGERS,
  scope='Conditional coupled mitochondrial protein renewal; human calibration absent; host resources charged once.')
 if mc.get('reference_closure') is not None:
  out['mitochondrial_renewal']['host_capacity']=out['mitochondrial_renewal']['capacity']*mc['host_capacity_multiplier']
 return out
