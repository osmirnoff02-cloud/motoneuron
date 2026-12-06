"""[codex] 2026-12-02. Guarded front door, same REST-FIX-005 physics and solver."""
import argparse,sys
from pathlib import Path
import execution_guard as G

def protocol_factory(C,base):
    def make(args,extra):
        p=base(args,extra);G.verify_protocol(p)
        p['candidate']['inherited_replaced_functions']=p['candidate'].get('replaced_functions',[])
        p['candidate']['replaced_functions']=['run_rest_v2_codex.'+x for x in
            ('options','verify_config','verify_solver_layout','configure_solver_kwargs','new_protocol')]
        files=[Path(__file__).resolve(),Path(G.__file__).resolve()]
        p['execution_guard']=dict(id='REST-INFRA-003',manifest_file=str(G.HERE/'wrapper_sources.json'),
            manifest_sha256=G.sha(G.HERE/'wrapper_sources.json'),
            guard_sources={f.relative_to(G.ROOT).as_posix():G.sha(f) for f in files},
            wrappers=G.protocol_wrappers(p),scope='Pre-import verification plus sys.modules registration for native input archives; biological and numerical settings unchanged.')
        return p
    return make

def main():
    pre=argparse.ArgumentParser(add_help=False);pre.add_argument('--output',type=Path);pre.add_argument('--resume',action='store_true');pre.add_argument('--carbon-fix',type=Path);pre.add_argument('--from-run',type=Path)
    a,_=pre.parse_known_args();help_only=any(x in sys.argv for x in ('--help','-h'))
    p=None
    if not help_only:
        if a.resume:p=G.sealed_protocol(a.output)
        elif a.carbon_fix:
            G.verify_fixture(a.carbon_fix)
            if a.from_run:p=G.sealed_protocol(a.from_run)
        else:raise ValueError('--carbon-fix required for a fresh run')
    C=G.load_candidate(p);C.candidate_protocol=protocol_factory(C,C.candidate_protocol)
    C.main()

if __name__=='__main__':main()
