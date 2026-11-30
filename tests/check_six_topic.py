"""Check a public six-topic output against its signed numerical reference."""
import argparse,json
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('output',type=Path);p.add_argument('--reference',choices=['R32-S1-smoke','R32-S1-restart','R3-rest120'],required=True);a=p.parse_args()
ref=ROOT/'tests/references'/a.reference
with np.load(a.output/'trace.npz') as x,np.load(ref/'trace.npz') as y:
    t,z=x['time_s'],x['state'];u,w=y['time_s'],y['state']
common,ia,ib=np.intersect1d(t,u,return_indices=True)
assert len(common)>=2 and z.shape[1]==4727 and np.isfinite(z).all()
assert t[0]==u[0] and t[-1]==u[-1]
error=float(np.max(abs(z[ia]-w[ib])/(1+abs(w[ib]))));assert error<=3e-5,error
read=lambda p:json.loads(p.read_bytes())
assert read(a.output/'schema.json')['columns']==read(ref/'schema.json')['columns']
assert len(read(a.output/'jit.json')['nopython'])>=150 and not read(a.output/'jit.json')['disabled']
print(json.dumps(dict(passed=True,max_scaled=error,common_times=len(common),reference=a.reference)))
