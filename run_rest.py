"""Execute the frozen REST-FIX-005 model. Each invocation uses an isolated Python process."""
import os,sys,json,hashlib,argparse,time,inspect,copy
from pathlib import Path
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
ROOT=Path(__file__).resolve().parent
RUNTIME=ROOT/'rest_runtime';ASSETS=ROOT/'rest'
sys.path.insert(0,str(RUNTIME));sys.path.insert(0,str(RUNTIME/'data/2026-12-02-rest-review'))
def read(p):return json.loads(Path(p).read_bytes())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(p,x):Path(p).write_text(json.dumps(x,indent=2,allow_nan=False)+'\n',encoding='utf8')

def load():
    # Catch accidental dependence on either the private workspace or the older public engine.
    forbidden=('e:/data_als/','d:/als/',str(ROOT/'runtime').replace('\\','/').lower()+'/',str(ROOT/'data').replace('\\','/').lower()+'/')
    def audit(event,args):
        if event=='open' and args and isinstance(args[0],(str,os.PathLike)):
            value=os.path.abspath(args[0]).replace('\\','/').lower()
            if value.startswith(forbidden):raise RuntimeError('Attempted read outside the frozen runtime: '+value)
    sys.addaudithook(audit)
    import run_candidate as candidate
    model=candidate.drv.load_model()
    import numba
    if numba.config.DISABLE_JIT:raise RuntimeError('Real Numba JIT is required')
    return candidate,model

def capture(candidate,model,protocol):
    import numpy as np
    host=model.rt.rt.host;captured={}
    class Ready(Exception):pass
    def stop(*a,**kw):
        local=inspect.currentframe().f_back.f_locals
        for k in ('base','fingerprint','schema','config','state_columns'):captured[k]=local[k]
        raise Ready
    original=host.solve_ivp;host.solve_ivp=stop
    try:
        sg=model.rt.rt.r.schedule([(0.,1.,0.,1.,0.)])
        opt,_=candidate.candidate_options(model,sg,protocol['biological'])
        model.api.run_integrated_neuron(sg,**opt,retain_dense_solver_output=False)
    except Ready:pass
    finally:host.solve_ivp=original
    assert captured
    return captured

def port_checkpoint(cp,built):
    """Apply only the reviewed publication metadata conversion; preserve every state."""
    import numpy as np
    original=read(ASSETS/'configuration_1520h.json')
    old=hashlib.sha256(json.dumps(original,sort_keys=True).encode()).hexdigest()
    if cp['fingerprint']==built['fingerprint']:
        assert cp['state_schema']==built['schema'] and np.array_equal(cp['baseline_state'],built['base'])
        return cp
    assert cp['fingerprint']==old, 'Unknown checkpoint configuration'
    assert cp['state_schema']==built['schema'] and np.array_equal(cp['baseline_state'],built['base'])
    # The exporter supplies an exact reviewed old/new metadata diff, not a general permissive migration.
    approval=read(ASSETS/'portability.json')
    expected=copy.deepcopy(original)
    for item in approval['configuration_changes']:
        cursor=expected
        for k in item['path'][:-1]:cursor=cursor[k]
        key=item['path'][-1];assert cursor[key]==item['old']
        value=item['new']
        if isinstance(value,str):
            for token,folder in (('{PACKAGE}',ROOT),('{RUNTIME}',RUNTIME)):
                if value.startswith(token):value=str(folder/value[len(token):].lstrip('\\/').replace('\\','/'))
        cursor[key]=value
    assert expected==json.loads(json.dumps(built['config'])), 'Unreviewed configuration change'
    out=copy.deepcopy(cp);out['fingerprint']=built['fingerprint']
    for owner in ('endolysosome','lysosome','branched_transport'):
        assert cp[owner]==original[owner]
        out[owner]=copy.deepcopy(built['config'][owner])
    assert out['state']==cp['state'] and out['baseline_state']==cp['baseline_state']
    return out

def integrate(c,m,protocol,cp,out,start,end,exchange_s=600.,oxidant=None,hourly=True):
    import numpy as np,numba
    from storage import Inputs,write
    host=m.rt.rt.host;native=host.append_substrates;active=False
    def options(model,schedule,bio):
        opt,record=c.candidate_options(model,schedule,bio)
        if oxidant is not None:opt['shared_redox_schedule']=[[start,end,1.,oxidant,1.]]
        return opt,record
    def layout(columns,p):
        nonlocal active
        c.check_layout(columns,p);assert columns[497]=='translation_free_AA_uM';active=True
    def exchange(z,old,params,ref,bio,nuc,control):
        if active:
            assert params[8]==3600. and control[0]==1.
            params=params.copy();params[8]=exchange_s
        return native(z,old,params,ref,bio,nuc,control)
    def solver(fun,local,p,kwargs):
        kw=c.configure_solver_kwargs(fun,local,p,kwargs)
        if hourly:
            exact=kw['jac'];matrix=None;last=None
            def jac(t,y):
                nonlocal matrix,last
                if matrix is None or abs(t-last)>=3600.:matrix=exact(t,y);last=t
                return matrix
            kw.update(jac=jac,first_step=1.)
        return kw
    c.drv.options=options;c.drv.verify_config=c.candidate_verify
    c.drv.verify_solver_layout=layout;c.drv.configure_solver_kwargs=solver
    out.mkdir(parents=True,exist_ok=False)
    desc=dict(protocol,start_s=start,end_s=end,effective_somatic_AA_exchange_s=exchange_s,proteolysis_AA_yield=.9,oxidant_multiplier=oxidant)
    write(out/'protocol.json',desc)
    tracker=Inputs(RUNTIME,out);tracker.install()
    begun=time.monotonic();host.append_substrates=exchange
    try:result=c.drv.run_block(m,desc,out,out.name,cp,start,end,tracker)
    finally:host.append_substrates=native;tracker.enabled=False
    checks=read(out/'checks.json');values=checks['checks']
    assert len(values)==577 and all(np.isfinite(v) and abs(v)<=5e-5 for v in values.values())
    assert checks['branched_balance_validation']['status']=='pass'
    dispatchers={id(v):v for mod in list(sys.modules.values()) if getattr(mod,'__file__',None) and str(getattr(mod,'__file__','')).startswith(str(RUNTIME)) for v in list(vars(mod).values()) if isinstance(v,numba.core.registry.CPUDispatcher) and v.signatures}
    assert len(dispatchers)>=150, f'Expected full native JIT, found {len(dispatchers)}'
    result_info=dict(hours=[start/3600,end/3600],wall_seconds=time.monotonic()-begun,native_checks=577,jit_dispatchers=len(dispatchers),artifacts={p.name:sha(p) for p in out.iterdir() if p.is_file()})
    save(out/'completed.json',result_info)
    print('COMPLETED',result_info['hours'],'wall',result_info['wall_seconds'],flush=True)
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scenario',choices=('inspect','smoke','rest','recovery','prepare'))
    p.add_argument('--output',required=True,type=Path)
    p.add_argument('--case',choices=('all','control','plus','minus'),default='all')
    p.add_argument('--days',type=int,default=28)
    p.add_argument('--smoke-seconds',type=float,default=120.)
    args=p.parse_args();out=args.output.resolve()
    if out.is_relative_to(ROOT) and not out.is_relative_to(ROOT/'outputs'):p.error('Use outputs/ or a directory outside the package')
    out.mkdir(parents=True,exist_ok=False)
    protocol=read(ASSETS/'protocol.json');c,m=load();built=capture(c,m,protocol)
    save(out/'built_configuration.json',built['config'])
    save(out/'built_layout.json',dict(fingerprint=built['fingerprint'],schema=built['schema'],columns=built['state_columns'],baseline=built['base'].tolist()))
    if args.scenario=='inspect':return
    cp=None
    if args.scenario!='prepare':
        hour=1448 if args.scenario=='rest' else 1520
        cp=port_checkpoint(read(ASSETS/f'checkpoint_{hour}h.json'),built)
        save(out/'initial_checkpoint.json',cp)
    if args.scenario=='smoke':
        for case in (('control','plus','minus') if args.case=='all' else (args.case,)):
            source=copy.deepcopy(cp);start=source['time_s'];end=start+args.smoke_seconds
            pr=dict(protocol,sample_s=min(10.,args.smoke_seconds/2))
            next_cp=integrate(c,m,pr,source,out/case/'pulse',start,end,oxidant={'control':1.,'plus':1.05,'minus':.95}[case])
            integrate(c,m,pr,next_cp,out/case/'withdrawal',end,end+120.,oxidant=1.)
    elif args.scenario=='rest':
        for hour in range(1448,1520,24):
            cp=integrate(c,m,protocol,cp,out/f'hours-{hour}-{hour+24}',hour*3600.,(hour+24)*3600.)
        from rest.verify import assess_rest
        report=assess_rest(out);save(out/'verdict.json',report)
        if not report['passed']:raise SystemExit(2)
    elif args.scenario=='recovery':
        if not 3<=args.days<=28:p.error('--days must be between 3 and 28')
        original=copy.deepcopy(cp)
        for case in (('control','plus','minus') if args.case=='all' else (args.case,)):
            cp=copy.deepcopy(original)
            for phase in range(args.days+1):
                start=cp['time_s'];end=start+(3600 if phase==0 else 86400)
                pr=dict(protocol,sample_s=10. if phase==0 else 300.)
                pr['experiment']=dict(recovery_day=phase)
                oxidant={'control':1.,'plus':1.05,'minus':.95}[case] if phase==0 else 1.
                cp=integrate(c,m,pr,cp,out/case/('pulse' if phase==0 else f'recovery-day-{phase:02d}'),start,end,oxidant=oxidant)
        if args.case=='all':
            from rest.verify import assess_recovery
            report=assess_recovery(out,args.days);save(out/'verdict.json',report)
            if not report['passed']:raise SystemExit(2)
    elif args.scenario=='prepare':
        for stage in read(ASSETS/'preparation.json'):
            pr=stage['protocol'];h=stage['start_h']
            while h<stage['end_h']:
                end=min(h+stage['chunk_h'],stage['end_h'])
                cp=integrate(c,m,pr,cp,out/f'hours-{h:g}-{end:g}',h*3600.,end*3600.,exchange_s=stage['effective_exchange_s'],hourly=bool(pr.get('first_step_s')))
                h=end
        save(out/'final_checkpoint.json',cp)
        import numpy as np
        fresh=np.load(out/'hours-0-1/initial_rhs.npz',allow_pickle=False)
        original=np.load(ASSETS/'initial_rhs.npz',allow_pickle=False)
        assert np.array_equal(fresh['state'],original['state'])
        initial_error=float(np.max(abs(fresh['rhs']-original['rhs'])/(1+abs(original['rhs']))))
        assert initial_error<=3e-5
        from rest.verify import assess_rest
        report=assess_rest(out)
        report.update(scenario='complete_preparation_0_1520h',fresh_initial_state_exact=True,initial_rhs_scaled_error=initial_error)
        save(out/'verdict.json',report)
        if not report['passed']:raise SystemExit(2)
if __name__=='__main__':main()
