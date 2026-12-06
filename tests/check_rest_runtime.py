"""Fresh full-RHS, real-JIT, checkpoint and signed-pulse verification for REST-FIX-005."""
import argparse,sys,time,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
import run_rest as r
import numpy as np

def error(actual,expected):
    assert actual.shape==expected.shape and np.isfinite(actual).all()
    return float(np.max(abs(actual-expected)/(1+abs(expected))))

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();out=a.output.resolve();out.mkdir(parents=True,exist_ok=False)
    begun=time.monotonic();p=r.read(r.ASSETS/'protocol.json');c,m=r.load();built=r.capture(c,m,p)
    reference=np.load(r.ASSETS/'verification_reference.npz',allow_pickle=False)
    # Fresh construction: the actual native RHS and state must reproduce the original hour-zero inputs.
    initial=r.read(r.ASSETS/'preparation.json')[0]['protocol'];initial=dict(initial,sample_s=.5)
    r.integrate(c,m,initial,None,out/'fresh-start',0.,1.,exchange_s=3600.,hourly=False)
    fresh=np.load(out/'fresh-start/initial_rhs.npz',allow_pickle=False)
    assert np.array_equal(fresh['state'],reference['initial_state'])
    start_error=error(fresh['rhs'],reference['initial_rhs']);assert start_error<=3e-5
    checkpoint=r.port_checkpoint(r.read(r.ASSETS/'checkpoint_1520h.json'),built)
    records={}
    for case,value in (('control',1.),('plus',1.05),('minus',.95)):
        pr=dict(p,sample_s=10.);start=checkpoint['time_s'];end=start+3600.
        after=r.integrate(c,m,pr,checkpoint,out/case/'pulse',start,end,oxidant=value)
        r.integrate(c,m,pr,after,out/case/'withdrawal',end,end+120.,oxidant=1.)
        pulse=np.load(out/case/'pulse/initial_rhs.npz');withdrawal=np.load(out/case/'withdrawal/initial_rhs.npz')
        errs=dict(initial_rhs=error(pulse['rhs'],reference[case+'_initial_rhs']),pulse_end=error(np.asarray(after['state']),reference[case+'_pulse_end']),withdrawal_rhs=error(withdrawal['rhs'],reference[case+'_withdrawal_rhs']))
        assert all(x<=3e-5 for x in errs.values()),(case,errs)
        assert np.array_equal(pulse['state'],checkpoint['state']) and np.array_equal(withdrawal['state'],after['state'])
        records[case]=errs
    result=dict(passed=True,fresh_initial_state_exact=True,fresh_initial_rhs_scaled_error=start_error,branches=records,tolerance=3e-5,wall_seconds=time.monotonic()-begun,scope='Fresh hour-zero RHS and 1 s integration; full one-hour signed pulses and control from 1520 h, each with 120 s withdrawal restart; not a new 28-day recovery or 1520 h preparation')
    r.save(out/'verification.json',result);print(json.dumps(result),flush=True)
if __name__=='__main__':main()
