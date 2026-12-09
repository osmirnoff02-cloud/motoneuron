"""Recalculate the accepted rest/recovery criteria from newly integrated trajectories.

[claude] 2026-12-08: adapted from release 0.9.0 for the single engine folder engine/; glucose readouts addressed by
column name.  The criteria themselves (criteria.py) are unchanged."""
from pathlib import Path
import argparse,json,hashlib,sys,csv
import numpy as np
from . import criteria as c
ROOT=Path(__file__).resolve().parents[1];RUNTIME=ROOT/'engine'
GLUCOSE=tuple(f'carbon_{s}_{q}glucose_uM' for q in ('external_','') for s in ('soma','process','terminal'))
def glucose(blocks):
    cols=[str(x) for x in blocks[0]['columns']]
    found=[[i for i,x in enumerate(cols) if x==n] for n in GLUCOSE]
    assert all(len(f)==1 for f in found),'glucose columns must be unique'
    return [f[0] for f in found]
def read(p):return json.loads(Path(p).read_bytes())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def match(control,branch):
    assert len(control)==len(branch)
    assert np.array_equal(control[0]['state'][0],branch[0]['state'][0])
    for a,b in zip(control,branch):
        assert np.array_equal(a['time'],b['time']) and np.array_equal(a['columns'],b['columns'])
        ao,bo=a['options'].copy(),b['options'].copy()
        sa,sb=ao.pop('shared_redox_schedule'),bo.pop('shared_redox_schedule')
        assert ao==bo and sa[0][:3]==sb[0][:3] and sa[0][4]==sb[0][4]
        if b['protocol']['experiment']['recovery_day']:assert sa==sb
c.match=match

def load_block(folder):
    seal=read(folder/'completed.json')
    for n,h in seal['artifacts'].items():assert sha(folder/n)==h,(folder,n)
    checks=read(folder/'checks.json')
    assert len(checks['checks'])==577 and all(np.isfinite(v) and abs(v)<=5e-5 for v in checks['checks'].values())
    assert checks['branched_balance_validation']['status']=='pass'
    with np.load(folder/'trace.npz',allow_pickle=False) as z:t,x,cols=z['time_s'],z['state'],z['columns']
    cfg=read(folder/'config.json');mito=cfg['shared_redox']['mitochondria'];o=mito['offset']
    mass=x[:,o:o+21].reshape(len(x),3,7);h,d=mass[:,:,0],mass[:,:,1]
    cap=h*(1-mito['parameters']['capacity_drag']*d/(h+d))/np.asarray(mito['reference']['functional_ref'])
    rates=c.rates(folder,cfg,x[-1],t[-1],sorted(folder.glob('final_rhs_*.npz'))[-1].name)
    assert np.isfinite(x).all() and x.shape[1]==4727 and np.array_equal(x[-1],read(folder/'checkpoint.json')['state'])
    return dict(time=t,state=x,columns=cols,cap=cap,cap_rhs=np.asarray(rates['capacity_pp_day'])/cap[-1],protocol=read(folder/'protocol.json'),options=read(folder/'inputs.json')['options'],config=cfg)

def context(block):
    cfg=block['config'];layout=read(ROOT/'rest/readout_groups.json')
    assert block['columns'].tolist()==layout['columns']
    sys.path.insert(0,str(RUNTIME));sys.path.insert(0,str(RUNTIME/'data/neuron-model'))
    from model_contracts import load_module
    tree=load_module(RUNTIME/'data/2026-11-29-branched-transport-v25/transport.py','rest_readout_tree').Coupling(cfg['branched_transport'])
    mod=load_module(RUNTIME/'data/2026-11-28-lysosome-N1111-fixes/lysosome_branch_v2.py','rest_readout_lumen')
    lumen=mod.LysosomeBranch(mod.BranchParameters(**cfg['lysosome']['branch']['parameters']))
    return layout['groups'],cfg,tree,lumen

def joined(blocks):
    for a,b in zip(blocks,blocks[1:]):assert a['time'][-1]==b['time'][0] and np.array_equal(a['state'][-1],b['state'][0])
    return c.regular(blocks)

def plot(blocks,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    t,x,cap=joined(blocks);h=t/3600;g=glucose(blocks)
    fig,axs=plt.subplots(3,1,figsize=(10,9),sharex=True,constrained_layout=True)
    for j,side in enumerate(('soma','process','terminal')):
        axs[0].plot(h,cap[:,j]*100,label=side)
        axs[1].plot(h,x[:,g[j]],label=side)
        axs[2].plot(h,x[:,g[3+j]],label=side)
    axs[0].set_ylabel('Mitochondrial capacity (% reference)');axs[0].axhline(95,color='gray',ls='--',label='Project minimum')
    axs[1].set_ylabel('External glucose (µM)');axs[2].set_ylabel('Intracellular glucose (µM)');axs[2].set_xlabel('Model time (h)')
    for ax in axs:ax.legend();ax.grid(alpha=.2)
    fig.suptitle('REST-FIX-005 | AA exchange 600 s; AA recovery 0.900')
    fig.savefig(out/'readouts.png',dpi=150);plt.close(fig)
    with (out/'readouts.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f);w.writerow(['time_h',*[f'capacity_{s}' for s in ('soma','process','terminal')],*[f'external_glucose_{s}_uM' for s in ('soma','process','terminal')],*[f'glucose_{s}_uM' for s in ('soma','process','terminal')]])
        w.writerows(np.column_stack((h,cap,x[:,g])))

def assess_rest(out):
    blocks=[load_block(out/f'hours-{h}-{h+24}') for h in range(1448,1520,24)];joined(blocks)
    args=context(blocks[0]);daily=[c.window([b],*args) for b in blocks];pooled=c.window(blocks,*args)
    readouts=[]
    for selection in [[b] for b in blocks]+[blocks]:
        t,x,cap=joined(selection);values=np.column_stack((cap,x[:,glucose(blocks)]));m=c.metrics(t,values)
        names=[f'capacity_{s}' for s in ('soma','process','terminal')]+list(GLUCOSE)
        readouts.append(dict(hours=(t[[0,-1]]/3600).tolist(),observables=[dict(name=n,mean=float(m['mean'][i]),start=float(m['start'][i]),end=float(m['end'][i]),trend_pct_day=float(m['trend'][i]),span_pct=float(m['span'][i])) for i,n in enumerate(names)]))
    reference=np.asarray(read(ROOT/'rest/checkpoint_1520h.json')['state']);actual=blocks[-1]['state'][-1]
    endpoint_error=float(max(np.max(abs(actual-reference)/(1+abs(reference))),np.max(abs(actual-reference)/(1+abs(actual)))))
    plot(blocks,out)
    return dict(scenario='rest_1448_1520h',daily=daily,pooled=pooled,readout_metrics=readouts,endpoint_scaled_error=endpoint_error,endpoint_tolerance=3e-5,passed=all(x['passed'] for x in daily) and pooled['passed'] and endpoint_error<=3e-5)

def assess_recovery(out,days):
    series={case:[load_block(out/case/('pulse' if j==0 else f'recovery-day-{j:02d}')) for j in range(days+1)] for case in ('control','plus','minus')}
    args=context(series['control'][0]);design=read(ROOT/'rest/recovery_protocol.json');cases={}
    for case,blocks in series.items():
        joined(blocks);daily=[c.window([b],*args) for b in blocks[-3:]];pooled=c.window(blocks[-3:],*args)
        result=dict(daily=daily,pooled=pooled)
        if case!='control':result['paired']=c.paired(series['control'],blocks,*args,design)
        result['passed']=all(v['passed'] for v in daily) and pooled['passed'] and result.get('paired',{}).get('passed',True)
        cases[case]=result;plot(blocks,out/case)
    return dict(scenario='one_hour_signed_oxidant_pulse',days_after_release=days,cases=cases,passed=all(v['passed'] for v in cases.values()))

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('scenario',choices=('rest','recovery'));ap.add_argument('--output',type=Path,required=True);ap.add_argument('--days',type=int,default=28);a=ap.parse_args()
    report=assess_rest(a.output) if a.scenario=='rest' else assess_recovery(a.output,a.days)
    (a.output/'verdict.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
    print('PASS' if report['passed'] else 'FAIL')
    raise SystemExit(0 if report['passed'] else 2)
