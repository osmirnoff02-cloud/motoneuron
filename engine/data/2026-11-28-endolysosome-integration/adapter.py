"""[codex] 2026-11-28. Optional N11.1.3 v3 integration, not human calibration.

Appends one 53-state tail independently of the carbon/mitochondrial owner.
The only host feedback is an early aggregate encounter input in nv[26].
It is a derived run-time input, not a new OrganelleParameters coefficient.
No function replacement, late derivative correction, or independent ATP pool.
"""
from dataclasses import dataclass, field, asdict
from pathlib import Path
import hashlib
import json
import sys
import numpy as np

D = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(D / 'neuron-model'))
from model_contracts import load_module, state_schema, check_checkpoint_schema

# The author's adapter imports this unique module name. The shared loader
# checks its path and never substitutes another service's identity.
EL = load_module(D / '2026-11-28-endolysosome-N1113-v3/endolysosome_v3.py', 'endolysosome_v3')
B = load_module(D / '2026-11-28-endolysosome-N1113-v3/branch_v3.py', '_accepted_endolysosome_branch_v3')
VERSION = 'endolysosome-host/1'
NAMES = tuple('endolysosome_' + n for n in EL.STATE)
SCHEMA_KEY = 'endolysosome_v3'

def digest(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, allow_nan=False).encode()).hexdigest()

def host_code():
    paths = [Path(__file__), D / '2026-10-23-pkn-organelle-network/model_api.py',
             D / '2026-10-28-takeuchi-balaji/adaptive_recycling_neuron.py']
    return {str(p.relative_to(D)).replace('\\', '/'): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}

@dataclass(frozen=True)
class EndolysosomeCouplingParameters:
    mode: str = 'observer'
    module_parameters: object = field(default_factory=EL.EndolysosomeParameters)
    static_controls: dict = field(default_factory=dict)
    tdp_signal_owner: object = None

    def record(self):
        if not isinstance(self.module_parameters, EL.EndolysosomeParameters):
            raise ValueError('Explicit v3 EndolysosomeParameters required')
        B.EndolysosomeBranch._check_settings(self.module_parameters, self.mode, self.static_controls,
                                             self.tdp_signal_owner, None)
        if self.tdp_signal_owner == 'external':
            raise ValueError('A nuclear TDP owner is not connected; use g_TDP=0 or explicitly declare soluble TDP proxy')
        return dict(mode=self.mode, module_parameters=asdict(self.module_parameters),
                    static_controls=dict(self.static_controls), tdp_signal_owner=self.tdp_signal_owner)

def enabled(p):
    if p is None:
        return False
    if not isinstance(p, EndolysosomeCouplingParameters):
        raise ValueError('EndolysosomeCouplingParameters required')
    p.record()
    return p.mode != 'off'

class Coupling:
    def __init__(self, branch, metadata):
        self.branch, self.metadata = branch, metadata
        self.offset = metadata['offset']

    def early_context(self, ctx, full_state):
        if self.branch.mode != 'aggregate_early':
            return ctx
        # No schedule here. The original network multiplies this by d[8].
        r = self.branch.early_factors(full_state[self.offset:])[B.EARLY_FACTOR]
        factor = self.metadata['positional_encounter_at_connection'] * r
        if not np.isfinite(factor) or factor < 0:
            raise ValueError('Invalid early aggregate encounter')
        if len(ctx[5]) != 26:
            raise ValueError('Another owner has changed the organelle runtime ABI')
        return ctx[:5] + (np.r_[ctx[5], factor],) + ctx[6:]

    def finish(self, host_state, full_state, derivative, fusion, controls):
        tail = full_state[self.offset:]
        schedule = dict(controls, fusion=float(fusion))
        return np.r_[derivative, self.branch.tail_rhs(host_state, tail, schedule_controls=schedule)]

    def checks(self, states, baseline):
        return self.branch.checks(states[:, self.offset:], baseline[self.offset:], states[:, :self.offset])

    def observation(self, states, segments, indices, controls):
        observations = [self.branch.observe(z[:self.offset], z[self.offset:],
                        schedule_controls=dict(controls[int(i)], fusion=float(segments[int(i), 12])))
                        for z, i in zip(states, indices)]
        return dict(version=VERSION, offset=self.offset, columns=NAMES, mode=self.branch.mode,
                    observations=observations, population_owner='N11.1.3',
                    shared_acidification_connected=False, KCNQ2_host_feedback=False,
                    human_calibration=False)

def prepare(base, columns, options, nv, checkpoint, attach_checkpoint):
    """Build or restore the branch; the host later validates the whole fingerprint."""
    requested = options.record()
    if not isinstance(attach_checkpoint, bool):
        raise ValueError('Boolean endolysosome_initialize_checkpoint required')
    off = len(base)
    saved = (checkpoint or {}).get('endolysosome')
    if saved is not None:
        if attach_checkpoint:
            raise ValueError('Already connected: restart must not reinitialize the branch')
        saved = json.loads(json.dumps(saved))
        if saved['version'] != VERSION or saved['options'] != requested or saved['host_code'] != host_code():
            raise ValueError('Endolysosome options/code changed: explicit migration required')
        if saved['offset'] != off or saved['configuration_digest'] != digest(saved['branch']):
            raise ValueError('Endolysosome offset/configuration changed')
        br, _ = B.EndolysosomeBranch.restart(saved['branch'], np.asarray(checkpoint['state'])[off:], columns)
        if not np.isfinite(saved['positional_encounter_at_connection']) or saved['positional_encounter_at_connection'] < 0:
            raise ValueError('Invalid connection encounter')
        baseline_tail = np.asarray(saved['baseline_tail'], float)
        br.validate_tail(baseline_tail)
        return np.r_[base, baseline_tail], Coupling(br, saved), False
    if checkpoint is not None and not attach_checkpoint:
        raise ValueError('Parent checkpoint needs explicit endolysosome_initialize_checkpoint=True')
    if checkpoint is None and attach_checkpoint:
        raise ValueError('Initialization flag requires a parent checkpoint')
    initial = np.asarray(checkpoint['state'] if checkpoint is not None else base, float)
    if initial.shape != (off,) or not np.isfinite(initial).all():
        raise ValueError('Invalid parent checkpoint shape or values')
    br, tail = B.EndolysosomeBranch.first_connection(columns, initial,
        parameters=options.module_parameters, mode=options.mode, static_controls=options.static_controls,
        tdp_signal_owner=options.tdp_signal_owner, aggregate_baseline=float(np.sum(base[37:45])),
        origin='explicit parent checkpoint' if checkpoint is not None else 'host baseline')
    metadata = dict(version=VERSION, count=len(NAMES), physical_states=EL.NP, bookkeeping_states=EL.NF,
        schema_key=SCHEMA_KEY, offset=off, options=requested, branch=br.config,
        configuration_digest=digest(br.config), baseline_tail=tail.tolist(), host_code=host_code(),
        positional_encounter_at_connection=float((1. - nv[21]) + nv[21] * max(initial[68], 0.)),
        aggregate_baseline_owner='host original baseline aggregate sum; fixed across restart',
        population_owner='N11.1.3 counts; no N11.1.1 pump-number or acidity bridge yet',
        acidity_owner='unit h; host normalized proteolytic capacity a; no independent pH feedback',
        limitations='KCNQ2 pool is an observer; no TDP/KCNQ2 cargo occupancy, ATP for organelle traffic, or AA return')
    return np.r_[base, tail], Coupling(br, metadata), checkpoint is not None

def migrate_parent_checkpoint(checkpoint, coupling, config, columns, baseline, schema, fingerprint, start):
    """Explicit switch-on: validate the original fingerprint, preserve every host value."""
    off = coupling.offset
    parent_config = dict(config)
    parent_config.pop('endolysosome')
    parent_schema = state_schema(columns[:off], parent_config)
    check_checkpoint_schema(checkpoint, parent_schema)
    if (checkpoint['fingerprint'] != digest(parent_config) or checkpoint['time_s'] != start
            or not np.array_equal(checkpoint['baseline_state'], baseline[:off])):
        raise ValueError('Parent checkpoint configuration/baseline/time changed before attachment')
    out = dict(checkpoint)
    out.update(state=np.r_[checkpoint['state'], coupling.metadata['baseline_tail']].tolist(),
               baseline_state=baseline.tolist(), state_schema=schema, fingerprint=fingerprint,
               endolysosome=coupling.metadata)
    return out

def align_schedule(schedule, segments, options):
    """Controls must cover the host intervals; never step over an unannounced edge."""
    if schedule is None:
        return [{} for _ in segments]
    records = list(schedule)
    allowed = set(EL.CONTROLS) - {'fusion'}
    last = None
    for rec in records:
        if set(rec) != {'start_s', 'end_s', 'controls'}:
            raise ValueError('Endolysosome schedule record requires start_s/end_s/controls')
        a, b = rec['start_s'], rec['end_s']
        if not np.isfinite([a, b]).all() or a >= b or (last is not None and a != last):
            raise ValueError('Contiguous finite endolysosome schedule required')
        last = b
        controls = rec['controls']
        if set(controls) - allowed or set(controls) & set(options.static_controls):
            raise ValueError('Unknown/duplicate control or fusion set outside the host schedule')
        EL.Inputs(**controls)
    result = []
    for row in segments:
        hits = [r for r in records if r['start_s'] <= row[0] and r['end_s'] >= row[1]]
        if len(hits) != 1:
            raise ValueError('Split host segments at every endolysosome schedule edge; full coverage required')
        result.append(dict(hits[0]['controls']))
    return result
