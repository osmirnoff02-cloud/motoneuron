"""Compare only common native output times; close factorial trajectory budgets by index."""
import argparse
import json
from pathlib import Path

from run_flux_audit import HERE, PARENT, ROOT, block_at, guard


def native_checks(folder):
    import numpy as np
    doc=guard.read(folder/'checks.json')
    checks=doc['checks']
    bad={k:v for k,v in checks.items() if not np.isfinite(v) or abs(v)>5e-5}
    return dict(count=len(checks),above_series_limit_in_native_units=bad,
                branched_validation=doc['branched_balance_validation']['status'])


def trace(folder):
    import numpy as np
    with np.load(folder/'trace.npz',allow_pickle=False) as data:
        return data['time_s'], data['state'], data['columns']


def compare(a,b):
    import numpy as np
    ta,xa,ca=trace(a)
    tb,xb,cb=trace(b)
    if not np.array_equal(ca,cb) or not np.array_equal(xa[0],xb[0]):
        raise ValueError('Different layout or initial state')
    t,ia,ib=np.intersect1d(ta,tb,return_indices=True)
    if len(t)<2 or t[0]!=ta[0] or t[-1]!=min(ta[-1],tb[-1]):
        raise ValueError('Missing exact endpoint; interpolation forbidden')
    a_,b_=xa[ia],xb[ib]
    delta=abs(a_-b_)
    err=delta/(1+abs(b_))
    idx=np.unravel_index(np.argmax(err),err.shape)
    return dict(times=len(t),start_s=t[0],end_s=t[-1],max_scaled=float(err.max()),
                symmetric_denominator_max=float((delta/(1+abs(a_))).max()),
                limiting_index=int(idx[1]),limiting_column=str(ca[idx[1]]),
                rRNA_abs_max=delta[:,385:387].max(0).tolist(),rRNA_end_diff=(a_[-1,385:387]-b_[-1,385:387]).tolist(),
                passed=bool(max(err.max(),(delta/(1+abs(a_))).max())<=3e-5))


def endpoints(folder,scale):
    import numpy as np
    t,x,cols=trace(folder)
    d=x[-1]-x[0]
    if len(cols)!=4727 or np.any(~np.isfinite(x)):
        raise ValueError('Bad physical trajectory')
    proteins=guard.read(ROOT/'data/2026-11-03-individual-ribosomal-proteins/protein_inputs.json')['proteins']
    process=d[392]-d[384]-d[708]
    builds=d[1920:2000]/(scale*np.array([r['copies'] for r in proteins]))
    rows=[]
    for j,sub in enumerate(('40S','60S')):
        mask=[r['subunit']==sub for r in proteins]
        err=max(abs(process-builds[mask]-d[709+j]-d[385+j]))
        if err>1e-11:
            raise ArithmeticError(f'Integrated rRNA budget differs at {folder}')
        rows.append(dict(subunit=sub,assembled=builds[mask][0],damage=d[709+j],
                         net=d[385+j],residual_max_all_RPs=err))
    return dict(duration=t[-1]-t[0],processed=process,transcribed=d[392],net=d[385:387].tolist(),
                initial=x[0,385:387].tolist(),final=x[-1,385:387].tolist(),subunits=rows,
                delta_ATP_ADP_AA_GTP=d[[120,121,497,499]].tolist(),
                min_ATP_ADP_AA_GTP=x[:,[120,121,497,499]].min(0).tolist(),
                capacity_end=guard.read(folder/'summary.json')['capacity_end'],checks=native_checks(folder))


def main():
    import numpy as np
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--hour',required=True,type=int,choices=[288,600])
    p.add_argument('--reference',required=True,type=Path)
    p.add_argument('--factorial',type=Path)
    p.add_argument('--output',required=True,type=Path)
    args=p.parse_args()
    ph=guard.sha(PARENT/'protocol.json')
    q=guard.sealed_protocol(args.reference)
    parent_row,_,_=block_at(args.hour,ph)
    if q['parent_checkpoint_sha256']!=parent_row['artifacts'][parent_row['checkpoint']]:
        raise ValueError('Incorrect common checkpoint')
    _,_,ordinary=block_at(args.hour+1,ph)
    rec=guard.read(args.reference/'commit_00000.json')
    if rec['protocol_sha256']!=guard.sha(args.reference/'protocol.json'):
        raise ValueError('Wrong replay protocol')
    guard.verify_entries(rec['artifacts'],args.reference)
    reference=(args.reference/rec['checkpoint']).parent
    doc=dict(hour=args.hour,source=guard.sha(__file__),checkpoint=q['parent_checkpoint_sha256'],
             reference_directory=args.reference.as_posix(),normal_vs_strict=compare(ordinary,reference),
             reference_checks=native_checks(reference))
    if args.factorial:
        flow=guard.read(HERE/'flux-audit-r1'/f'flux_{args.hour}h.json')
        branches={}
        for case in ('control','A','B','AB'):
            folder=args.factorial/f'h{args.hour}-{case}'
            seal=guard.read(folder/'completed.json')
            guard.verify_entries(seal['artifacts'],folder)
            branch=guard.read(folder/'protocol.json')
            if branch['parent_checkpoint_sha256']!=doc['checkpoint'] or branch['biological']!=q['biological']:
                raise ValueError('Mixed factorial source or biological background')
            branches[case]=endpoints(folder,flow['scale'])
        values={k:np.array(v['net']) for k,v in branches.items()}
        doc.update(factorial_directory=args.factorial.as_posix(),branches=branches,
                   control_vs_strict=compare(args.factorial/f'h{args.hour}-control',reference),
                   control_vs_normal=compare(args.factorial/f'h{args.hour}-control',ordinary),
                   factorial_effects={k:(v-values['control']).tolist() for k,v in values.items()},
                   interaction=(values['AB']-values['A']-values['B']+values['control']).tolist())
    with args.output.open('x',encoding='utf-8') as f:
        json.dump(doc,f,indent=1,allow_nan=False)
    print(args.output,doc['normal_vs_strict'])


if __name__=='__main__':
    main()
