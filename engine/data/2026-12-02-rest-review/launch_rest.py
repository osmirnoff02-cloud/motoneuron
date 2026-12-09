"""[codex] 2026-12-02. Public launch with source-pinned carbon closure preflight.

This guard precedes every new launch/resume; it never edits a checkpoint.
"""
import argparse
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import run_candidate as C
from storage import read,digest


def preflight(argv):
    p=argparse.ArgumentParser(add_help=False)
    p.add_argument('--output',type=Path);p.add_argument('--resume',action='store_true')
    p.add_argument('--carbon-fix',type=Path)
    a,_=p.parse_known_args(argv)
    if '--help' in argv or '-h' in argv:return
    if a.resume:
        bio=read(a.output/'protocol.json')['biological']
        fix=bio['carbon_fix'];path=Path(fix['source_file'])
        if digest(path)!=fix['source_sha256']:raise ValueError('Carbon fixture changed')
    else:
        path=a.carbon_fix
        if path is None:raise ValueError('--carbon-fix is required')
    doc=read(path)
    if doc.get('fix')!='REST-FIX-005' or not doc.get('sources'):
        raise ValueError('Audited construction-source record required')
    for rel,sha in doc['sources'].items():
        full=(C.ROOT/rel).resolve()
        if not full.is_relative_to(C.ROOT):raise ValueError('Source outside project')
        if digest(full)!=sha:raise ValueError('Carbon closure source changed; derive a new candidate: '+rel)
    print('Carbon construction sources verified',flush=True)


if __name__=='__main__':
    preflight(sys.argv[1:]);C.main()
