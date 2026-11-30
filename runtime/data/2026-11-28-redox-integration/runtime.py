"""[codex] 2026-11-28: explicit opt-in options and checked checkpoint migration.
No automatic long runs, donor inventories, or resetting of prior resources.
"""
from pathlib import Path
from dataclasses import dataclass,asdict
import sys
import inspect
import numpy as np
O=Path(__file__).resolve().parent;D=O.parent
sys.path.insert(0,str(D/'neuron-model'))
from model_contracts import load_module
sys.path.insert(0,str(D/'2026-11-15-carbon-coupling'))
rt=load_module(D/'2026-11-15-carbon-coupling/runtime.py','_redox28_carbon_runtime')
A=load_module(O/'adapter.py','_redox28_adapter_codex')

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
    """Capture host schema/context without evaluating the full compiled RHS."""
    box={};saved=rt.host.solve_ivp
    class Prepared(Exception):pass
    def stop(*args,**kwargs):
        frame=inspect.currentframe().f_back.f_locals
        box.update({k:frame[k] for k in ('base','fingerprint','schema','config','shared_context','shared_offset')})
        raise Prepared()
    rt.host.solve_ivp=stop
    try:rt.r.api.run_integrated_neuron(sg,**o,atol=1e-9,retain_dense_solver_output=False)
    except Prepared:pass
    finally:rt.host.solve_ivp=saved
    if not box:raise RuntimeError('Host preparation was not captured')
    return box

def migrate(sg,o,source):
    """Only same-parent checkpoint -> redox extension. Do not fake an unknown baseline/schema."""
    p=o['shared_redox_parameters'];parent_options=dict(o,shared_redox_parameters=p.parent)
    parent=prepare(sg,parent_options);target=prepare(sg,o)
    if source.get('state_schema')!=parent['schema']:
        raise ValueError('Source schema differs from the selected parent; migrate other extensions separately')
    if source.get('fingerprint')!=parent['fingerprint']:
        raise ValueError('Source configuration differs; do not silently combine parameter migration with redox migration')
    if not np.array_equal(source['baseline_state'],parent['base']):
        raise ValueError('Source construction baseline differs; no silent refit')
    z,account=A.transfer_state(source['state'],target['shared_context'])
    cp=dict(source,state=z.tolist(),baseline_state=target['base'].tolist(),fingerprint=target['fingerprint'],state_schema=target['schema'])
    report=dict(source_states=len(source['state']),target_states=len(z),stores=account,
        history='Original ledgers, time, event state and resources retained. Only C3 representation changed; new LDH/shuttle counters start here.')
    return cp,target,report
