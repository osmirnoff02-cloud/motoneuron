"""[codex] 2026-11-30. Matched full-neuron rest comparison and source-bound restart.

Local six-branch configuration corresponding to legacy-C1-G1; mouse transfer
changes only the effective mitochondrial turnover target. No resources refitted.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
os.environ.pop('NUMBA_DISABLE_JIT',None)
from pathlib import Path
from dataclasses import replace,asdict
import hashlib,json,sys,time,argparse
import numpy as np
import scipy,numba

B=Path(__file__).resolve().parent;D=B.parent
sys.path.insert(0,str(D/'neuron-model'))
from model_contracts import load_module
rt=load_module(D/'2026-11-28-redox-integration/runtime.py','_joint_rt')
api=rt.rt.r.api
# G7 v27, canonical Coupling.finish. Reject legacy or modified transports.
_native_path=(D/'2026-11-29-branched-transport-v25/transport.py').resolve()
if (Path(api._branched28.__file__).resolve()!=_native_path
        or api._branched28.VERSION!='G7-transport-donor-electrodiffusion-2.7'
        or hashlib.sha256(_native_path.read_bytes()).hexdigest()!='cfb93f8944685125a576a3ee9a9c14754b5473ddc4b545239e4fcc68d21f9f52'
        or Path(api._branched28.Coupling.finish.__code__.co_filename).resolve()!=_native_path):
    raise ValueError('Unreviewed transport source or non-native finish')
arithmetic_record=dict(unchanged_source_sha256='cfb93f8944685125a576a3ee9a9c14754b5473ddc4b545239e4fcc68d21f9f52',arithmetic='native G7 v27, no legacy v25 substitution')
R=load_module(D/'2026-11-21-mito-resource-review/resources.py','_stable_mito_resources21')
def read(p):return json.loads(p.read_bytes())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,v):p.write_text(json.dumps(v,indent=1,allow_nan=False,default=lambda x:x.tolist() if hasattr(x,'tolist') else str(x))+'\n',encoding='utf-8')

def options(sg,mouse):
    o=rt.options(sg,split_hk=False);red=o.pop('shared_redox_parameters')
    archived=read(D/'2026-11-22-mito-aa-exchange/AAX22claude_T300_N1A0G0_control_72h_config.json')
    parent=R.parameters_from_dict(archived['shared_redox']['parameters'])
    closure=read(D/'2026-11-28-mito-N0624-fixes/candidate_export.json')['closure']
    # R2a-HO: the mitochondrial reference always uses the three host ATP
    # pools at construction, even before a derived energy packet exists.
    closure=dict(closure, rest_ATP_source=R.RC.ORIGIN_ATP)
    parent=R.with_closure(parent,R.RC.closure(**closure),resources_without_mito=True)
    tr=api._branched28
    chains=D/'2026-11-28-branched-morphology-N0321-v3-results/chains_chains_v3.json'
    morph=D/'2026-11-25-neuromorpho-morphometry/per_neuron.csv'
    chain=tr.load_chain(chains,'ziller|WT20_2|uniform',4,expected_sha256=sha(chains))
    traffic=tr.load_traffic_path(morph,chain,expected_sha256=sha(morph))
    o=tr.fresh_host_inputs(o,chain,electrical_policy='density_HH_fixed_total_drives',chemical_cross_section='full_geometry',traffic_path=traffic,provenance='Joint V0 Ziller WT20_2 K4 conditional reference')
    o['electrical_schedule']=np.c_[sg[:,:2],np.zeros((len(sg),2))]
    o=tr.current_protocol(o,mode='absolute_pA')
    o['shared_redox_parameters']=replace(red,parent=parent)
    if mouse:o['shared_redox_parameters']=api.mitochondrial_turnover_parameters(o['shared_redox_parameters'])
    o['nuclear_transport_parameters']=replace(o.get('nuclear_transport_parameters') or api.NuclearTransportParameters(),competitor_total_uM=1.)
    o['lysosome_parameters']=api.LysosomeCouplingParameters()
    o['endolysosome_parameters']=api.EndolysosomeCouplingParameters(mode='aggregate_early')
    return o

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--duration',type=float,default=120.)
    parser.add_argument('--output',type=Path,default=B)
    args=parser.parse_args()
    assert args.duration>0 and np.isfinite(args.duration)
    output=args.output.resolve();output.mkdir(exist_ok=True)
    duration=args.duration
    start=time.monotonic();results={}
    solver=dict(output_step_s=min(1.,duration/2),max_step_s=min(.5,duration/2),rtol=1e-8,atol=1e-10,
        solver_method='BDF',solver_sparse_jacobian=True,center_solver_coordinates=True,retain_dense_solver_output=False)
    for label,mouse in [('human_prior',False),('mouse_transfer',True)]:
        folder=output/label;folder.mkdir(exist_ok=False)
        sg=rt.rt.r.schedule([(0.,duration,0.,1.,0.)]);o=options(sg,mouse)
        save(folder/'protocol.json',dict(segments=sg,solver=solver,parameters=asdict(o['shared_redox_parameters']),arithmetic=arithmetic_record))
        print(label,'full host started',flush=True)
        r=api.run_integrated_neuron(sg,**o,**solver)
        assert r['time_s'][-1]==duration and r['state'].shape[1]==4727 and np.isfinite(r['state']).all()
        save(folder/'config.json',r['config']);save(folder/'checks.json',r['checks']);save(folder/'checkpoint.json',r['checkpoint'])
        np.savez_compressed(folder/'trace.npz',time_s=r['time_s'],state=r['state'],columns=np.asarray(r['columns']))
        # Read the shared observation by its established owner, not an inferred column.
        obs=next(v['mitochondrial_renewal'] for v in r.values() if isinstance(v,dict) and 'mitochondrial_renewal' in v)
        record=dict(capacity_start=obs['capacity'][0],capacity_end=obs['capacity'][-1],
            host_capacity_end=obs.get('host_capacity',obs['capacity'])[-1],
            ATP_start=r['state'][0,[120,136,282]],ATP_end=r['state'][-1,[120,136,282]],
            GTP_start=r['state'][0,[499,576]],GTP_end=r['state'][-1,[499,576]],
            elapsed_total_s=time.monotonic()-start,nfev=r['nfev'],time_s=r['time_s'][-1],checks=r['checks'],fingerprint=r['checkpoint']['fingerprint'])
        results[label]=record
        save(folder/'summary.json',record)
        if mouse:
            sg2=rt.rt.r.schedule([(duration,duration+.01,0.,1.,0.)])
            resume=api.run_integrated_neuron(sg2,**options(sg2,True),checkpoint=r['checkpoint'],**dict(solver,output_step_s=.005,max_step_s=.005))
            assert np.array_equal(resume['state'][0],r['state'][-1])
            assert resume['checkpoint']['fingerprint']==r['checkpoint']['fingerprint']
            save(folder/'restart_checks.json',dict(no_reset=True,checks=resume['checks'],end_s=resume['time_s'][-1]))
            try:api.run_integrated_neuron(sg2,**options(sg2,False),checkpoint=r['checkpoint'],**solver)
            except ValueError as exc:
                assert 'fingerprint' in str(exc).lower() or 'baseline' in str(exc).lower(), str(exc)
                record['wrong_profile_restart_rejected']=str(exc)
            else:raise AssertionError('Incompatible profile checkpoint accepted')
        print(label,'completed',time.monotonic()-start,flush=True)
    old,new=results['human_prior'],results['mouse_transfer']
    assert old['fingerprint']!=new['fingerprint']
    sources={str(Path(m.__file__).resolve().relative_to(D)):sha(Path(m.__file__)) for m in list(sys.modules.values())
        if getattr(m,'__file__',None) and Path(m.__file__).suffix=='.py' and Path(m.__file__).resolve().is_relative_to(D)}
    save(output/'host_checks.json',dict(results=results,solver=solver,sources=sources,python=sys.version,numpy=np.__version__,scipy=scipy.__version__,numba=numba.__version__,jit_disabled=numba.config.DISABLE_JIT,
        scope=f'Matched local 4727-state six-branch rest, {duration} s; no long-term whole-neuron or human validation'))
    print('FULL HOST COMPLETE',time.monotonic()-start,flush=True)

if __name__=='__main__':main()
