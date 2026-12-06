"""[codex] 2026-12-02. Capture current legacy requests, reclose, check full RHS and short pairs."""
import argparse
from dataclasses import fields,replace
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
sys.path.insert(0,str(HERE))
import run_candidate as C
import audit_host as A
from storage import read,write,digest,committed


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output',type=Path,required=True)
    ap.add_argument('--seconds',type=float,default=120.)
    ap.add_argument('--fixture',type=Path,help='New immutable fixture path; default is inside output')
    args=ap.parse_args();args.output.mkdir(parents=True,exist_ok=False)
    import numpy as np
    prior=ROOT/'tmp/runtime-rest-equilibrium_claude/c6-prepare24-ndpkfix-yellen-prior-normal'
    original=read(prior/'protocol.json')
    print('Loading model',flush=True);model=C.drv.load_model()
    doc=dict(author='codex',date='2026-12-02',fix='REST-FIX-005',
        rule='Fresh host before shared carbon finish: freeze legacy net glycolytic ATP, ETC request and construction ATP. Rebuild carbon kinetics/boundary with the existing prepare rule; no late checkpoint fitting.',
        scenarios={},checks={})
    boxes={}
    for turn in ('prior','fornasiero'):
        bio=dict(original['biological']);bio['turnover']=turn
        # Source records for the two turnover branches have their own solved mito reference.
        other=ROOT/f'tmp/runtime-rest-equilibrium_claude/c6-prepare24-ndpkfix-yellen-{turn}-normal'
        bio=read(other/'protocol.json')['biological']
        box=A.capture(model,C.W.ndpk_options,bio)
        mz,old,off,mc,controls=box['mito_args']
        conf=box['locals']['config']['shared_redox']['parameters']
        entry=dict(before={k:conf[k] for k in C.FIELDS},after=dict(
            reference_gly_ATP_uM_s=old[[124,149,301]].tolist(),
            reference_ETC_H_uM_s=old[[249,259]].tolist(),
            reference_terminal_OX_uM_s=float(old[302]),
            reference_ATP_uM=box['state'][[120,136,282]].tolist()),
            source_protocol_sha256=digest(other/'protocol.json'),
            source_fingerprint=box['locals']['fingerprint'],
            pre_fix_ATP_rate=box['rhs'][[120,136,282]].tolist())
        doc['scenarios']['yellen-'+turn]=entry;boxes[turn]=(bio,box)
        write(args.output/f'old-{turn}.json',A.summarize(box))
        print('Old RHS',turn,entry['pre_fix_ATP_rate'],flush=True)
    doc['checks']['turnover_reference_equal']=(doc['scenarios']['yellen-prior']['after']==doc['scenarios']['yellen-fornasiero']['after'])
    assert doc['checks']['turnover_reference_equal']
    doc['sources']={str(Path(m.__file__).resolve().relative_to(ROOT)):digest(m.__file__)
        for m in list(sys.modules.values()) if getattr(m,'__file__',None) and Path(m.__file__).suffix=='.py' and Path(m.__file__).resolve().is_relative_to(ROOT)}
    path=args.fixture or args.output/'carbon_reference_fix005.json';write(path,doc)
    doc=read(path)  # Same JSON list/tuple representation used by the sealed CLI protocol.
    checks={}
    for turn,(bio,oldbox) in boxes.items():
        bio=dict(bio);entry=doc['scenarios']['yellen-'+turn]
        bio['carbon_fix']=dict(id='REST-FIX-005',before=entry['before'],after=entry['after'],
            source_file=str(path.resolve()),source_sha256=digest(path),rule=doc['rule'])
        def prove(box,fun,span,state):
            cols=list(box['locals']['state_columns']);base=box['rhs']
            for name in C.COUNTERS:
                i=cols.index(name);probe=state.copy();probe[i]+=123456.789
                if not np.array_equal(fun(span[0],probe),base):raise AssertionError('Counter feeds back: '+name)
            box['counter_proof']=True
        new=A.capture(model,C.candidate_options,bio,inspect_callback=prove)
        C.candidate_verify(new['locals']['config'],bio)
        report=A.summarize(new);write(args.output/f'new-{turn}.json',report)
        old=oldbox['rhs'];now=new['rhs'];cols=new['locals']['state_columns']
        o=oldbox['mito_args'][1];n=new['mito_args'][1]
        assert np.array_equal(o,n), 'Pre-carbon host requests changed'
        assert np.array_equal(new['state'][[120,121,122,136,137,138,282,283,284,315,316,317]],
                              oldbox['state'][[120,121,122,136,137,138,282,283,284,315,316,317]])
        mito_indices=[i for i,c in enumerate(cols) if c.startswith('mito_')]
        assert np.array_equal(new['state'][mito_indices],oldbox['state'][mito_indices]), 'Mitochondria were rescaled'
        assert abs(now[136])<abs(old[136])/10
        assert np.allclose(now[[120,136,282]]+now[[121,137,283]]+now[[122,138,284]],0,atol=1e-10)
        checks[turn]=dict(n_states=len(new['state']),old_ATP_rate=old[[120,136,282]],new_ATP_rate=now[[120,136,282]],
            pre_carbon_host_bit_exact=True,initial_adenylates_creatine_bit_exact=True,
            mitochondrial_initial_state_bit_exact=True,
            ten_counter_dependencies_zero=new['counter_proof'],
            carbon_fingerprint_changed=new['locals']['fingerprint']!=oldbox['locals']['fingerprint'])
        print('New RHS',turn,checks[turn]['new_ATP_rate'],flush=True)
    write(args.output/'initial_checks.json',dict(passed=True,checks=checks))
    # All expensive modules stay in one process. The driver still stores exact sources and runtime.
    C.drv.load_model=lambda:model
    C.drv.options=C.candidate_options;C.drv.verify_config=C.candidate_verify;C.drv.verify_solver_layout=C.check_layout
    C.drv.configure_solver_kwargs=C.configure_solver_kwargs
    runs={}
    for turn in ('prior','fornasiero'):
        for precision in ('normal','tight'):
            out=args.output/f'pilot-{turn}-{precision}'
            a=C.drv.parser().parse_args(['--output',str(out),'--energy','yellen','--turnover',turn,
                '--precision',precision,'--phase','diagnostic','--duration-s',str(args.seconds),
                '--chunk-s',str(args.seconds),'--sample-s','10','--max-step-s','1',
                '--aa-exchange-s','3600','--local-aa-exchange-s','3600'])
            extra=dict(rest_fix=ROOT/'data/2026-12-01-rest-equilibrium/rest_fix_closure.json',
                ndpk_fix=ROOT/'data/2026-12-01-rest-equilibrium/ndpk_rest_fix004.json',carbon_fix=path,
                inert_mask=ROOT/'data/2026-12-01-rest-equilibrium/inert_mask_rest_num001.json',
                counter_atol=1e-6 if precision=='normal' else 1e-8)
            C.drv.new_protocol=lambda a,e=extra:C.candidate_protocol(a,e)
            print('Pilot',turn,precision,flush=True);C.drv.execute(a)
            row=committed(out)[-1];block=(out/row['checkpoint']).parent
            trace=np.load(block/'trace.npz');runs[turn,precision]=(out,trace)
            summary=read(block/'summary.json');print('END',turn,precision,summary['capacity_end'],flush=True)
        a=runs[turn,'normal'][1];b=runs[turn,'tight'][1]
        # Native sampled output includes forced times plus event rows. Compare exact common times.
        common,ia,ib=np.intersect1d(a['time_s'],b['time_s'],return_indices=True)
        error=np.max(abs(a['state'][ia]-b['state'][ib])/(1+abs(b['state'][ib])))
        if error>3e-5:raise AssertionError(('Precision pair failed',turn,error))
        checks[turn]['precision_pair']=dict(max_scaled=float(error),threshold=3e-5,shared_times=len(common))
    write(args.output/'verification.json',dict(author='codex',date='2026-12-02',passed=True,
        checks=checks,duration_s=args.seconds,scope='Full-state fresh construction and short dynamics; no 72 h acceptance'))
    print('ALL CHECKS PASSED',flush=True)


if __name__=='__main__':main()
