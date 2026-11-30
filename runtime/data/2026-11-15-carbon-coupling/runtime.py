"""Codex: explicit reference capture, full-state migration and long protocols."""
from pathlib import Path
import sys,json,inspect,hashlib
import numpy as np
import coupling as carbon
from model_contracts import load_module
B=Path(__file__).resolve().parent;D=B.parent
sys.path.insert(0,str(D/'2026-11-15-aa-gsh-nadph'))
prev=load_module(D/'2026-11-15-aa-gsh-nadph/run.py','_carbon15_prior_run')
shared=prev.prev;host=shared.host;r=prev.r
r.B=B;r.PREFIX='CAR15_';r.SPARSE=True
read=lambda p:json.loads(Path(p).read_bytes())
CP=D/'2026-11-15-aa-gsh-nadph/runs_v2/AGN15_control_middle_72h_checkpoint.json'

class Capture(Exception):pass
def setup(sg,o):
    box={};saved=host.solve_ivp
    def stop(*args,**kw):
        f=inspect.currentframe().f_back.f_locals
        box.update({k:f[k] for k in ('base','fingerprint','schema','config','shared_context','shared_offset')})
        box['rate']=args[0](args[1][0],args[2]);raise Capture()
    host.solve_ivp=stop
    try:r.api.run_integrated_neuron(sg,**o,atol=1e-9,retain_dense_solver_output=False)
    except Capture:pass
    finally:host.solve_ivp=saved
    if not box:raise RuntimeError('Setup was not captured')
    return box

def reference(profile='Burley'):
    path=B/f'reference_{profile}.json'
    if path.exists():return read(path)
    sg=r.schedule([(0.,.01,0.,1.,0.)]);box=setup(sg,prev.options(sg,profile))
    z,dx=box['base'],box['rate'];cfg=box['config']
    params=dict(reference_gly_ATP_uM_s=dx[[124,149,301]].tolist(),reference_ETC_H_uM_s=dx[[249,259]].tolist(),
        reference_terminal_OX_uM_s=float(dx[302]),reference_ATP_uM=z[[120,136,282]].tolist(),
        carbon_H_per_O2=cfg['budget']['protons_per_O2'],carbon_H_per_ATP=cfg['budget']['protons_per_exported_ATP'])
    data=dict(date='2026-11-15',parameters=params,profile=profile,source='Unperturbed legacy SupplyParameters full RHS at its construction baseline; all intervention multipliers=1, no fit to loads or late recovery.',
        legacy_fingerprint=box['fingerprint'],source_checkpoint=str(CP),legacy_states=len(z),base= z.tolist(),rate=dx.tolist(),config=cfg)
    r.save(f'reference_{profile}',data)
    return data

def options(sg,profile='Burley',**kw):
    o=prev.options(sg,profile)
    o['shared_redox_parameters']=carbon.CarbonCouplingParameters(**reference(profile)['parameters'],**kw)
    return o

def migrate(sg,o,old):
    box=setup(sg,o);n=len(old['state'])
    assert n==4503 and np.array_equal(box['base'][:n],old['baseline_state'])
    cp=dict(old,state=old['state']+box['base'][n:].tolist(),baseline_state=box['base'].tolist(),fingerprint=box['fingerprint'],state_schema=box['schema'])
    return cp,box

VARIANTS={'control':{},'repeated':{},'continuous':{},'low_supply':dict(carbon_external_support=.25),
          'low_supply_rest':dict(carbon_external_support=.25),
          'low_supply_half_HK':dict(carbon_external_support=.25,carbon_HK_activity=.5),
          'half_transport':dict(carbon_transport_activity=.5),'half_HK':dict(carbon_HK_activity=.5),
          'legacy':dict(carbon_enabled=False),'closed':dict(carbon_boundary_open=False)}

def run_case(name='control',hours=72.,tight=False):
    tag=f'{name}_{hours:g}h'+('_tight' if tight else '')
    if (B/f'{tag}_done.json').exists():return
    old=read(CP);branch='control' if name=='low_supply_rest' else name if name in ('control','continuous') else 'repeated'
    sg=shared.previous.prior.schedule(branch,old['time_s'],hours)
    o=options(sg,**VARIANTS[name]);cp,box=migrate(sg,o,old)
    r.save(tag+'_migration',dict(old_states=len(old['state']),new_states=len(cp['state']),old_state_exact=True,old_baseline_exact=True,
        construction_baseline_derivative=box['rate'],carbon=box['config']['shared_redox'],origin_time_s=cp['origin_time_s'],new_pool_history='Declared only at connection; original 4503 states not reset'))
    atol=np.r_[shared.previous.prior.prior.a.atol(),np.full(carbon.NS,1e-9)];atol[4458]=1e-12
    out=r.run(tag,sg,o,checkpoint=cp,retain_dense_solver_output=False,center_solver_coordinates=True,
       output_step_s=600,max_step_s=150 if tight else 300,rtol=3e-8 if tight else 1e-7,atol=atol*(.3 if tight else 1.))
    assert np.array_equal(out['state'][0],cp['state'])
    r.save(tag+'_done',dict(no_reset=True,checks=out['checks'],hours=hours,case=name,states=out['state'].shape[1],
        start_s=float(out['time_s'][0]),end_s=float(out['time_s'][-1]),config=out['config']['shared_redox']))

def electric(profile='Burley',amp=25,post=None):
    cp=read(post) if post else None;start=cp['time_s'] if cp else 0.
    on=start+.2;off=on+(.5 if profile=='Burley' else 1.)
    sg=r.schedule([(start,on,0,1,0),(on,off,0,1,0),(off,off+1,0,1,0)])
    o=options(sg,profile)
    if cp is None:
        original=shared.options(sg,profile,1,1);original['shared_redox_parameters']=o['shared_redox_parameters'];original['local_GAP43_turnover_multiplier']=1.;o=original
    tag=f'electric_{profile}_{amp}'+('_post' if cp else '')
    out=r.run(tag,sg,o,checkpoint=cp,electrical_schedule=np.c_[sg[:,:2],[0,amp,0],[0,0,0]],retain_dense_solver_output=False,
        center_solver_coordinates=True,output_step_s=.0002,max_step_s=.0025,rtol=1e-8,atol=1e-10)
    r.save(tag+'_features',dict(features=r.features_mod.features(out,on,off,profile),checks=out['checks'],start_s=start,
       no_reset=cp is None or np.array_equal(out['state'][0],cp['state'])))

def restart():
    old=read(CP);middle=old['time_s']+36*3600
    cp=read(B/f'CAR15_repeated_72h_segment_{int(middle)}_checkpoint.json')
    sg=shared.previous.prior.schedule('repeated',old['time_s'],72.)
    sg=sg[sg[:,1]>middle].copy();sg[0,0]=middle
    o=options(sg);atol=np.r_[shared.previous.prior.prior.a.atol(),np.full(carbon.NS,1e-9)];atol[4458]=1e-12
    out=r.run('repeated_restart36h',sg,o,checkpoint=cp,retain_dense_solver_output=False,center_solver_coordinates=True,
      output_step_s=600,max_step_s=300,rtol=1e-7,atol=atol)
    original=np.load(B/'CAR15_repeated_72h_trace.npz')['state'][-1]
    delta=abs(out['state'][-1]-original);scale=1e-7+np.maximum(abs(original),abs(out['state'][-1]))
    r.save('restart_check',dict(all_states_no_reset=bool(np.array_equal(out['state'][0],cp['state'])),
      max_absolute=float(delta.max()),max_scaled=float((delta/scale).max()),
      ATP_max_absolute=float(delta[[120,136,282]].max()),carbon_pool_max_absolute=float(delta[np.r_[4478,4503:4514]].max()),
      checks=out['checks'],scope='Same 72 h repeated protocol; independently resumed final 36 h, no reset/refit'))

if __name__=='__main__':
    if sys.argv[1]=='suite':
        run_case('control',1.)
        for name in ('control','repeated','continuous','low_supply','half_transport','half_HK','legacy'):
            run_case(name)
        run_case('repeated',tight=True)
        electric('Burley',25)
        electric('Burley',25,B/'CAR15_repeated_72h_checkpoint.json')
    elif sys.argv[1]=='reference':print(reference(sys.argv[2] if len(sys.argv)>2 else 'Burley')['parameters'])
    elif sys.argv[1]=='electric':electric(sys.argv[2],int(sys.argv[3]),sys.argv[4] if len(sys.argv)>4 else None)
    else:run_case(sys.argv[1],float(sys.argv[2]) if len(sys.argv)>2 else 72.,'tight' in sys.argv)
