"""Check this experiment's regenerated analysis or one independent 120 s arm."""
import argparse,csv,hashlib,json
from pathlib import Path
import numpy as np
BASE=Path(__file__).resolve().parent
OBSERVABLES=('calcium_uM','active_calpain_relative','primary_cleavage','nuclear_uM_equiv','cytoplasmic_uM_equiv',
             'net_export_uM_equiv','aggregate_intact','aggregate_fragments','aggregate_total','import_uM_equiv','export_uM_equiv')
CHECKS=('aggregate_balance','TDP_lineage_balance','enzyme_balance','nct_TDP_lineage','nct_TDP_projection','nct_nuclear_projection')
def read(p):return json.loads(p.read_bytes())
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def grid(folder):
    x=np.genfromtxt(folder/'observations.csv',names=True,delimiter=',')
    t=x['time_s'];assert t[0]==0 and t[-1]==120 and (np.diff(t)>0).all()
    i=np.searchsorted(t,np.arange(121));assert np.allclose(t[i],np.arange(121),rtol=0,atol=1e-10)
    assert all(np.isfinite(x[k]).all() for k in x.dtype.names)
    return x[i]
def compare_analysis(folder):
    for name in ('contrasts.csv','absolute_values.csv'):
        with (folder/name).open(newline='') as f:actual=list(csv.reader(f))
        with (BASE/'results'/name).open(newline='') as f:expected=list(csv.reader(f))
        assert actual==expected,'Numerical table or flag changed: '+name
    assert read(folder/'validation.json')==read(BASE/'results/validation.json')
    with (folder/'contrasts.csv').open(newline='') as f:rows=list(csv.DictReader(f))
    assert len(rows)==66 and sum(r['resolved']=='True' for r in rows)==60
    images={name:dict(sha256=digest(folder/(name+'.png')),matches_reference=digest(folder/(name+'.png'))==digest(BASE/'results'/(name+'.png')))
            for name in ('early_response','tdp_pools','aggregation_transport')}
    return dict(passed=True,contrasts=66,resolved=60,unresolved=6,numerical_tables_and_flags_exact=True,images=images)
def compare_arm(folder,arm):
    standard=BASE/'reference'/arm;tight=BASE/'reference'/(arm+'_tight')
    completion=read(folder/'completion.json');ref=read(standard/'completion.json')
    assert completion['time_s']==120 and completion['n_states']==4727
    assert completion['start_digest']==ref['start_digest'],'Different initialization'
    protocol=read(folder/'protocol.json');original=read(standard/'protocol.json')
    for name in ('arm','case','segments','solver','source_sha256'):assert protocol[name]==original[name],name
    assert protocol['runner_sha256']==digest(BASE/'run_experiment.py'),'The replay did not use this public runner'
    assert not protocol['numba_disable_jit']
    jit=read(folder/'jit.json');assert not jit['disabled'] and len(jit['nopython'])>=150
    checks=read(folder/'checks.json');assert all(abs(checks[k])<1e-7 for k in CHECKS)
    a,b,c=grid(folder),grid(standard),grid(tight)
    errors={}
    for key in OBSERVABLES:
        delta=abs(a[key]-b[key]);allowance=np.maximum(10*abs(b[key]-c[key]),1e-12)
        assert (delta<=allowance).all(),(key,float(np.max(delta/allowance)))
        errors[key]=dict(max_abs=float(np.max(delta)),max_allowance_ratio=float(np.max(delta/allowance)))
    return dict(passed=True,arm=arm,duration_s=120,integer_times=121,observables=len(OBSERVABLES),
      initial_state_digest=completion['start_digest'],real_jit_signatures=len(jit['nopython']),
      criterion='At every integer second, absolute replay/reference difference <= max(10 * ordinary/tight reference difference, 1e-12) in each observable native unit. A reproduction envelope, not biological uncertainty.',
      errors=errors,observation_bytes_exact=digest(folder/'observations.csv')==digest(standard/'observations.csv'),runner_sha256=protocol['runner_sha256'])
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',choices=['analysis','arm']);p.add_argument('folder',type=Path)
    p.add_argument('--arm',choices=['rest','load','block','load_block'],default='load');a=p.parse_args()
    result=compare_analysis(a.folder) if a.mode=='analysis' else compare_arm(a.folder,a.arm)
    print(json.dumps(result,indent=2))
