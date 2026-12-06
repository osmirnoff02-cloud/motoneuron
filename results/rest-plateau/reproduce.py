"""Reproduce the REST-FIX-005 evidence figures from bundled numerical records.

This script rechecks published summaries; it does not integrate the neuron model.
"""
from pathlib import Path
import argparse,csv,hashlib,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE=Path(__file__).resolve().parent
def read(name):return json.loads((BASE/name).read_bytes())
def rows(name):
    with (BASE/name).open(newline='',encoding='utf8') as f:return list(csv.DictReader(f))
def passing_glucose(row,kind):
    return all(row['supplemental'][str(i)][kind]['passing'] for i in (4508,4511))
def first_pass(windows,glucose=False):
    for j,r in enumerate(windows):
        if j<2:continue
        recent=windows[j-2:j+1]
        physical=not r['pooled_failed'] and all(not x['daily_failed'] for x in recent)
        other=passing_glucose(r,'pooled') and all(passing_glucose(x,'daily') for x in recent)
        if physical and (other or not glucose):return r['end_h']
    return None
def main(output):
    output.mkdir(parents=True,exist_ok=False)
    if (BASE/'manifest.json').exists():
        for row in read('manifest.json')['files']:
            raw=(BASE/row['path']).read_bytes()
            assert len(raw)==row['bytes'] and hashlib.sha256(raw).hexdigest()==row['sha256'],row['path']
    summary=read('windows.json');w=summary['windows'];x=np.array([r['end_h'] for r in w])
    assert first_pass(w)==1352 and first_pass(w,True)==1520
    assert all(r['passed']=='True' and abs(float(r['trend_pct_day']))<=.1 and float(r['range_pct'])<=1 for r in rows('final_window_metrics.csv'))
    assert read('verification.json')['passed'] and read('precision.json')['passed']
    final=np.genfromtxt(BASE/'final_72h.csv',delimiter=',',names=True)
    assert len(final)==865 and final['time_h'][0]==1448 and final['time_h'][-1]==1520
    assert np.allclose(np.diff(final['time_h']),1/12,rtol=0,atol=1e-10)
    for field in ('capacity_soma','capacity_process','capacity_terminal'):assert (final[field]>=.95).all()
    fig,ax=plt.subplots(3,1,figsize=(10,9),sharex=True,layout='constrained')
    for key,label,color in [('daily_failed','24-hour window','#ba5a24'),('pooled_failed','72-hour window','#0e637b')]:
        ax[0].plot(x,[len(r[key]) for r in w],color=color,lw=2,marker='o',ms=3,label=label)
    ax[0].set_title('Resting-state criteria passed in REST-FIX-005',loc='left',weight='bold')
    ax[0].set_ylabel('Outside limits\n(original 867 states)');ax[0].set_ylim(-1,38);ax[0].legend(frameon=False)
    colors=['#176a80','#bb561f','#618b40'];names=['Soma','Process','Terminal']
    for j,(name,color) in enumerate(zip(names,colors)):
        ax[1].plot(x,[100*r['capacities_end'][j] for r in w],color=color,lw=2,label=name)
    ax[1].axhline(95,color='#555',ls='--',lw=1,label='Project minimum: 95%')
    ax[1].set_ylim(94.8,98.8);ax[1].set_ylabel('Mitochondrial capacity\n% of model reference');ax[1].legend(frameon=False,ncol=2,fontsize=9)
    for i,label,color in [(4511,'Glucose inside process','#176a80'),(4508,'Glucose outside process','#bb561f')]:
        ax[2].plot(x,[r['supplemental'][str(i)]['pooled']['trend_pct_day'] for r in w],label=label,color=color,lw=2)
    ax[2].axhspan(-.1,.1,color='#c1dec6',alpha=.55,label='Trend limit: ±0.1%/day')
    ax[2].set_ylabel('Glucose trend over 72 h\n% per day');ax[2].set_xlabel('End of observation window (model hours)')
    ax[2].legend(frameon=False,fontsize=9)
    for a in ax:
        a.axvline(1352,color='#777',ls=':',lw=1);a.axvline(1520,color='#385f41',ls=':',lw=1)
        a.grid(axis='y',alpha=.2);a.spines[['right','top']].set_visible(False)
    fig.savefig(output/'rest_plateau.png',dpi=155);plt.close(fig)
    records=rows('recovery.csv');timing=read('recovery_timing.json')
    for r in records:
        hours=int(float(r['days_after_release'])*24)
        horizon=read(f'recovery_{hours}h.json')['horizons'][str(hours)]
        observer=horizon['cases'][r['branch']]['paired']['observers']['capacity_'+r['compartment']]
        assert float(r['remaining_fraction'])==observer['remaining_fraction']
        assert float(r['end_difference_percentage_points'])==100*observer['at_end']
        assert (r['all_criteria_passed']=='True')==horizon['passed']
    assert timing['first_complete_day_after_sustained_return']==26
    assert all(r['all_criteria_passed']=='True' for r in records if float(r['days_after_release'])==28)
    fig,ax=plt.subplots(1,2,figsize=(11,4.8),sharey=True,layout='constrained')
    for a,branch,label in zip(ax,['plus','minus'],['One-hour oxidant input +5%','One-hour oxidant input −5%']):
        for name,color in zip(names,colors):
            selected=[r for r in records if r['branch']==branch and r['compartment']==name.lower()]
            a.plot([float(r['days_after_release']) for r in selected],[100*float(r['remaining_fraction']) for r in selected],marker='o',lw=2,color=color,label=name)
        a.axhspan(0,10,color='#c1dec6',alpha=.55);a.axhline(10,color='#555',ls='--',lw=1)
        a.axvline(26,color='#555',ls=':',lw=1)
        a.set_title(label);a.set_xlabel('Days after removal of perturbation');a.set_ylim(0,100);a.set_xticks([3,7,14,21,28]);a.grid(axis='y',alpha=.2);a.spines[['right','top']].set_visible(False)
    ax[0].set_ylabel('Capacity deviation remaining\n% of peak difference from matched control');ax[0].legend(frameon=False)
    fig.suptitle('Recovery from a small perturbation of the REST-FIX-005 plateau',weight='bold')
    fig.savefig(output/'rest_recovery.png',dpi=155);plt.close(fig)
    result=dict(original_867_confirmed_h=first_pass(w),including_glucose_confirmed_h=first_pass(w,True),
      final_capacities=w[-1]['capacities_end'],final_glucose_trend_pct_day={r:w[-1]['supplemental'][r]['pooled']['trend_pct_day'] for r in ('4508','4511')},
      recovery_all_criteria_confirmed_days=timing['first_complete_day_after_sustained_return'],
      figure_sha256={name:hashlib.sha256((output/name).read_bytes()).hexdigest() for name in ('rest_plateau.png','rest_recovery.png')})
    (output/'summary.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(json.dumps(result,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    main(p.parse_args().output)
