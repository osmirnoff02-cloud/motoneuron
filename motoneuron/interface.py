"""Motoneuron six-topic public interface. Codex, 2026-11-30.

R3.2 spatial arithmetic + S1 ISR initialization; original TDP kinetics retained.
Use each model revision in a fresh Python process.
"""
from pathlib import Path
from dataclasses import replace
import hashlib, importlib.util, json, sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
D=ROOT/'runtime/data'
sys.path.insert(0,str(ROOT))
sys.path.insert(0,str(D/'neuron-model'))
from model_contracts import load_module
rt=load_module(D/'2026-11-28-redox-integration/runtime.py','_joint_rt')
api=rt.rt.r.api
from .stable_ring_gradients import install
ARITHMETIC=install(api._branched28)
from .series_options import configure

def options(segments,case='legacy-C1-G1'):
    """Rebuild the accepted joint fixture, including positive somatic NDPK capacity."""
    cases=dict(json.loads((ROOT/'models/six-topic-cases.json').read_bytes())['cases'])
    if case not in cases:raise ValueError('Unknown accepted case '+case)
    o=rt.options(segments,split_hk=False)
    red=o.pop('shared_redox_parameters')
    resources=load_module(D/'2026-11-21-mito-resource-review/resources.py','_stable_mito_resources21')
    archived=json.loads((D/'2026-11-22-mito-aa-exchange/AAX22claude_T300_N1A0G0_control_72h_config.json').read_bytes())
    parent=resources.parameters_from_dict(archived['shared_redox']['parameters'])
    closure=json.loads((D/'2026-11-28-mito-N0624-fixes/candidate_export.json').read_bytes())['closure']
    parent=resources.with_closure(parent,resources.RC.closure(**closure),resources_without_mito=True)
    tr=api._branched28
    chains=D/'2026-11-28-branched-morphology-N0321-v3-results/chains_chains_v3.json'
    morph=D/'2026-11-25-neuromorpho-morphometry/per_neuron.csv'
    digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    chain=tr.load_chain(chains,'ziller|WT20_2|uniform',4,expected_sha256=digest(chains))
    path=tr.load_traffic_path(morph,chain,expected_sha256=digest(morph))
    o=tr.fresh_host_inputs(o,chain,electrical_policy='density_HH_fixed_total_drives',chemical_cross_section='full_geometry',traffic_path=path,provenance='Joint V0 Ziller WT20_2 K4 conditional reference')
    o['electrical_schedule']=np.c_[segments[:,:2],np.zeros((len(segments),2))]
    o=tr.current_protocol(o,mode='absolute_pA')
    o['shared_redox_parameters']=replace(red,parent=parent)
    o['nuclear_transport_parameters']=replace(o.get('nuclear_transport_parameters') or api.NuclearTransportParameters(),competitor_total_uM=1.)
    o['lysosome_parameters']=api.LysosomeCouplingParameters()
    o['endolysosome_parameters']=api.EndolysosomeCouplingParameters(mode='aggregate_early')
    return configure(o,rt,api,cases[case])

def run(duration_s=.005,*,case='legacy-C1-G1',checkpoint=None,tight=False,rest=False):
    start=0. if checkpoint is None else checkpoint['time_s']
    segments=rt.rt.r.schedule([(start,start+duration_s,0.,1.,0.)])
    kw=dict(output_step_s=1. if rest else .001,max_step_s=.5 if rest else (.0005 if tight else .001),
            rtol=3e-9 if tight else 1e-8,atol=1e-11 if tight else 1e-10,
            solver_method='BDF',solver_sparse_jacobian=True,center_solver_coordinates=True,retain_dense_solver_output=False)
    return api.run_integrated_neuron(segments,**options(segments,case),checkpoint=checkpoint,**kw)
