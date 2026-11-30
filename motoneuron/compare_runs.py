"""Verify implementation and per-execution identities before comparing trajectories."""
import hashlib,json
from pathlib import Path
import numpy as np
def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def checked(folder):
    folder=Path(folder);record=json.loads((folder/'execution.json').read_bytes())
    for file,expected in record['files'].items():
        if digest(folder/file)!=expected:raise ValueError('Execution file hash differs: '+file)
    with np.load(folder/'trace.npz') as a:t,z=a['time_s'],a['state']
    if not np.isfinite(z).all():raise ValueError('Nonfinite states')
    return record,t,z
def compare(left,right,tolerance=3e-5):
    a,t,z=checked(left);b,u,w=checked(right)
    if a['implementation']!=b['implementation']:raise ValueError('Different implementations cannot form a strict pair')
    if a['case']!=b['case']:raise ValueError('Different physical configurations')
    # Native outputs include initialization samples. Compare only identical physical times.
    common,ia,ib=np.intersect1d(t,u,return_indices=True)
    if len(common)<2:raise ValueError('Insufficient common times')
    error=float(np.max(abs(z[ia]-w[ib])/(1+abs(w[ib]))))
    if error>tolerance:raise ValueError('Trajectory tolerance exceeded')
    return dict(common_times=len(common),max_scaled=error,tolerance=tolerance,passed=True,
                left_execution=digest(Path(left)/'execution.json'),right_execution=digest(Path(right)/'execution.json'))

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('left',type=Path);parser.add_argument('right',type=Path)
    args=parser.parse_args()
    print(json.dumps(compare(args.left,args.right)))
