"""[codex] 2026-12-02. REST-INFRA-003: verify and register the executed wrapper chain."""
import hashlib,json,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
ROLE_FIELDS=(('wrapper','wrapper_sha256'),('numerics_wrapper','numerics_wrapper_sha256'),('ndpk_wrapper','ndpk_wrapper_sha256'))

def read(path):return json.loads(Path(path).read_text(encoding='utf-8-sig'))
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def verify_entries(entries,root=ROOT):
    root=Path(root).resolve()
    for rel,want in entries.items():
        path=(root/rel).resolve()
        if not path.is_relative_to(root) or not path.is_file() or sha(path)!=want:
            raise ValueError('Executed source missing or changed: '+str(rel))

def protocol_wrappers(protocol):
    c=protocol['candidate'];out={}
    for key,hkey in ROLE_FIELDS:
        rel=Path(c[key]).as_posix()
        if rel in out and out[rel]!=c[hkey]:raise ValueError('Conflicting wrapper hashes')
        out[rel]=c[hkey]
    if len(out)!=3:raise ValueError('Incomplete wrapper chain')
    return out

def verify_fixture(path):
    doc=read(path)
    if doc.get('fix')!='REST-FIX-005' or not doc.get('sources'):
        raise ValueError('Audited construction-source record required')
    verify_entries(doc['sources'])

def verify_protocol(protocol):
    verify_entries(protocol_wrappers(protocol))
    guard=protocol.get('execution_guard')
    if guard:
        if guard['id']!='REST-INFRA-003':raise ValueError('Unknown execution guard')
        if sha(guard['manifest_file'])!=guard['manifest_sha256']:raise ValueError('Wrapper manifest changed')
        verify_entries(guard['guard_sources'])
    fix=protocol['biological']['carbon_fix'];path=Path(fix['source_file'])
    if fix.get('id')!='REST-FIX-005':raise ValueError('Unsupported carbon candidate')
    if sha(path)!=fix['source_sha256']:raise ValueError('Carbon fixture changed')
    verify_fixture(path)

def sealed_protocol(run):
    run=Path(run);path=run/'protocol.json'
    if sha(path)!=read(run/'protocol_seal.json')['sha256']:raise ValueError('Protocol seal differs')
    p=read(path);verify_protocol(p);return p

def load_candidate(protocol=None):
    manifest=read(HERE/'wrapper_sources.json');verify_entries(manifest['sources'])
    if protocol is not None:verify_protocol(protocol)
    # Hash checks above happen BEFORE any previously unregistered wrapper executes.
    sys.path.insert(0,str(ROOT/'data/2026-12-02-rest-review'))
    import run_candidate as C
    for module in (C.W,C.W.nf,C.W.rfx):
        rel=Path(module.__file__).resolve().relative_to(ROOT).as_posix()
        if manifest['sources'].get(rel)!=sha(module.__file__):raise ValueError('Unexpected loaded wrapper')
        previous=sys.modules.get(module.__name__)
        if previous is not None and previous is not module:raise ValueError('Wrapper module name collision')
        sys.modules[module.__name__]=module
    return C
