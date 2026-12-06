"""[codex] 2026-11-28: explicit opt-in options and checked checkpoint migration.
No automatic long runs, donor inventories, or resetting of prior resources.
"""
from pathlib import Path
from dataclasses import dataclass,asdict
import sys
O=Path(__file__).resolve().parent;D=O.parent
sys.path.insert(0,str(D/'neuron-model'))
from model_contracts import load_module
sys.path.insert(0,str(D/'2026-11-15-carbon-coupling'))
rt=load_module(D/'2026-11-15-carbon-coupling/runtime.py','_redox28_carbon_runtime')
A=load_module(O/'adapter.py','_redox28_adapter_codex')
layout=load_module(O/'checkpoint_layout.py','_redox_checkpoint_layout')

def options(sg,profile='Burley',*,enabled=True,split_hk=True,mitochondria=False,redox=None,**carbon_overrides):
    o=rt.options(sg,profile,**carbon_overrides)
    p=o['shared_redox_parameters']
    if mitochondria:
        M=load_module(D/'2026-11-21-mito-integration/coupling.py','_stable_mito_integration21')
        if split_hk:
            @dataclass(frozen=True)
            class SplitHKMitoParameters(M.MitoCarbonParameters,A.C.SplitHKCarbonCouplingParameters):
                pass
            p=SplitHKMitoParameters(**asdict(p))
        else:p=M.MitoCarbonParameters(**asdict(p))
    elif split_hk:p=A.C.SplitHKCarbonCouplingParameters(**asdict(p))
    o['shared_redox_parameters']=A.RedoxV3Parameters(p,redox or A.R.RedoxParameters(),enabled)
    return o

def setup(sg,o):return rt.setup(sg,o)

def prepare(sg,o):
    return layout.prepare(rt.host,rt.r.api,sg,o)

def migrate(sg,o,source):
    """Insert redox pools in a verified same-parent checkpoint and preserve its physical history."""
    return layout.migrate(rt.host,rt.r.api,A,sg,o,source)
