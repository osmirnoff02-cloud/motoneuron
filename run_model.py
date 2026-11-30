"""Run the signed six-topic configuration through the published interface."""
import argparse,hashlib,inspect,json,os,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--protocol',choices=['smoke','whole','rest120'],default='smoke')
    p.add_argument('--case',default='legacy-C1-G1')
    p.add_argument('--checkpoint',type=Path)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--tight',action='store_true')
    p.add_argument('--forbid-root',type=Path,action='append',default=[],help=argparse.SUPPRESS)
    a=p.parse_args();out=a.output.resolve()
    if out.is_relative_to(ROOT) and not out.is_relative_to(ROOT/'outputs'):
        p.error('Inside the repository, output must be below outputs/')
    out.mkdir(parents=True,exist_ok=False)
    os.environ.setdefault('NUMBA_CACHE_DIR',str(out.parent/'numba-cache'))
    os.environ.setdefault('MPLCONFIGDIR',str(out.parent/'matplotlib-cache'))
    os.environ.setdefault('OMP_NUM_THREADS','1')
    import numpy as np,numba
    from threadpoolctl import threadpool_limits
    limit=threadpool_limits(1)
    if numba.config.DISABLE_JIT:raise RuntimeError('Real JIT is required')
    def save(name,value):
        (out/name).write_text(json.dumps(value,indent=2,allow_nan=False,default=lambda x:x.tolist() if hasattr(x,'tolist') else str(x)),encoding='utf8')
    reads=set();busy=False
    def audit(event,args):
        nonlocal busy
        if event!='open' or busy or not isinstance(args[0],str):return
        busy=True
        try:
            f=Path(args[0]).resolve()
            if any(f.is_relative_to(v.resolve()) for v in a.forbid_root):raise RuntimeError('Forbidden working-copy read: '+str(f))
            if f.is_relative_to(ROOT/'runtime') and f.is_file():reads.add(f.relative_to(ROOT).as_posix())
        finally:busy=False
    sys.addaudithook(audit)
    from motoneuron import interface as model
    print('Imported public R3.2 + S1 interface',flush=True)
    host=model.rt.rt.host;original=host.solve_ivp
    def observe(fun,span,y0,*args,**kwargs):
        local=inspect.currentframe().f_back.f_locals
        derivative=fun(span[0],y0)
        assert len(derivative)==4727 and np.isfinite(derivative).all()
        np.save(out/'initial_rhs.npy',derivative)
        save('schema.json',{k:local[v] for k,v in [('config','config'),('schema','schema'),('fingerprint','fingerprint'),('columns','state_columns'),('baseline','base')]})
        from numba.core.registry import CPUDispatcher
        signatures={}
        for m in tuple(sys.modules.values()):
            f=getattr(m,'__file__',None)
            if f and str(ROOT/'runtime').lower() in str(f).lower():
                for k,v in tuple(vars(m).items()):
                    if isinstance(v,CPUDispatcher) and v.nopython_signatures:signatures[str(v.py_func.__module__)+'.'+v.py_func.__name__]=list(map(str,v.nopython_signatures))
        assert len(signatures)>=150
        save('jit.json',dict(disabled=False,nopython=signatures))
        print('Full RHS finite; real nopython kernels:',len(signatures),flush=True)
        return original(fun,span,y0,*args,**kwargs)
    host.solve_ivp=observe
    cp=None if a.checkpoint is None else json.loads(a.checkpoint.read_bytes())
    begin=time.monotonic()
    try:r=model.run(120. if a.protocol=='rest120' else .010 if a.protocol=='whole' else .005,case=a.case,checkpoint=cp,tight=a.tight,rest=a.protocol=='rest120')
    finally:host.solve_ivp=original
    assert np.isfinite(r['state']).all()
    if cp is not None:assert np.array_equal(r['state'][0],cp['state'])
    save('checkpoint.json',r['checkpoint'])
    np.savez_compressed(out/'trace.npz',time_s=r['time_s'],state=r['state'])
    save('summary.json',dict(version='0.8.0',implementation='R3.2 + S1',human_calibrated=False,case=a.case,protocol=a.protocol,
         time_s=float(r['time_s'][-1]),states=r['state'].shape[1],elapsed_s=time.monotonic()-begin,
         arithmetic=model.ARITHMETIC,checks=r['checks'],nfev=r['nfev'],solver=r['solver_settings']))
    save('runtime_reads.json',sorted(reads))
    identity=ROOT/'provenance/six_topic_runtime.json'
    if identity.exists():
        definition=json.loads(identity.read_bytes())
        for row in definition['files']:
            assert hashlib.sha256((ROOT/row['public']).read_bytes()).hexdigest()==row['public_sha256'],row['public']
        save('execution.json',dict(implementation=hashlib.sha256(identity.read_bytes()).hexdigest(),case=a.case,
            files={n:hashlib.sha256((out/n).read_bytes()).hexdigest() for n in ('trace.npz','checkpoint.json','schema.json','initial_rhs.npy','summary.json','jit.json')}))
    print(json.dumps(dict(output=str(out),time_s=float(r['time_s'][-1]),elapsed_s=time.monotonic()-begin)),flush=True)
if __name__=='__main__':main()
