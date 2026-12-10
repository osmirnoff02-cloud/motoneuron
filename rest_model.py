"""Motoneuron REST-FIX-005 engine: explicit public interface.  [claude] 2026-12-08 (r2 2026-12-09: nuclear-transport
adjustment), public name rest_model.py.

Nothing in the engine is replaced at run time.  Every setting reaches the model through a documented argument:
  * build settings (BuildSettings): somatic amino-acid exchange time, oxidant multiplier, Kv7/KCNQ conductance and
    gate, constant soma current.  They enter the model options and therefore the recorded configuration;
  * solver settings (Hooks): complete signed forward Jacobian (REST-NUM-003) with an explicit reuse rule, first step,
    coordinates integrated as increments, observers and an optional stop at the first soma spike.  They reach the
    host through its keyword solver_extension;
  * scenario rules on the right-hand side: host keywords derivative_adjustment, kcnq_current_off and
    nuclear_transport_adjustment (a callable that receives the parameter vector of the nuclear-transport block in its
    finish call and returns the vector to use there).
  * optional tdp_seeded_capture_schedule rows [start_s, end_s, k, active_fraction], one per block.
    Omitting the schedule stops recruitment and preserves any accumulated capture on restart.
State columns are addressed by name.  The build information (columns, schema, configuration, baseline, fingerprint)
comes from the host's before_solve hook, not from the caller's frame.  Checkpoints move between builds only by
port_checkpoint (release configuration -> this build) and Engine.port (one build -> another), which assert that
every configuration and baseline difference belongs to the changed settings; the state vector is never touched.
"""
import os
import sys
import json
import copy
import time
import hashlib
from dataclasses import dataclass, replace
from pathlib import Path

for _key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_key] = '1'
ROOT = Path(__file__).resolve().parent
ENGINE = ROOT / 'engine'
ASSETS = ROOT / 'rest'
REVIEW = ENGINE / 'data/2026-12-02-rest-review'
NATIVE_CHECKS = 577
CHECK_LIMIT = 5e-5
RELEASE_AA_EXCHANGE_S = 3600.          # value recorded in the release configuration rest/configuration_1520h.json
EXCHANGE_PATH = ('translation_substrates', 'AA_exchange_s')
# Configuration entries that the host derives from the Kv7/KCNQ settings (rest closure with fixed total drives)
KV7_CONFIGURATION = ('absolute_kcnq', 'kcnq_coupling', 'ion_background_reference', 'ion_baseline',
                     'passive_chloride_reference', 'pump_leak_closure')
# Baseline columns that the host derives from the KCNQ gate (initial gate values at the baseline voltages)
KV7_BASELINE = ('KCNQ_soma_gate', 'KCNQ_process_gate')
# Digests of the baseline host state kept by the endolysosome and lysosome records; they follow any baseline change
BASELINE_DIGESTS = (('endolysosome', 'branch', 'connection', 'host_state_sha256'), ('endolysosome', 'configuration_digest'),
                    ('lysosome', 'initial_host_state_sha256'))
# [claude] 2026-12-09 (0.10.1). Values that the build solves numerically (mitochondrial renewal reference, RNA
# initialization, baseline state) differ in their last digits between CPUs and BLAS/numpy kernels (measured up to
# 5e-12 relative).  A checkpoint of the release configuration is accepted when they agree within PORT_RTOL; solver
# residuals (SOLVER_RESIDUALS) need only stay below PORT_RESIDUAL; the baseline digests then follow the build.
PORT_RTOL = 1e-9
PORT_RESIDUAL = 1e-9
SOLVER_RESIDUALS = ('residual', 'constraint_residual', 'RP_total_max_error_uM', 'max_RNA_carrier_rate_uM_s')


def read(path):
    return json.loads(Path(path).read_bytes())


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def plain(x):
    if hasattr(x, 'tolist'):
        return x.tolist()
    if hasattr(x, '__dataclass_fields__'):
        return {k: getattr(x, k) for k in x.__dataclass_fields__}
    if isinstance(x, (tuple, set)):
        return list(x)
    raise TypeError(type(x).__name__)


def save(path, obj):
    """New file only; never replaces an existing result."""
    with open(path, 'x', encoding='utf8') as handle:
        handle.write(json.dumps(obj, indent=1, default=plain, allow_nan=False) + '\n')


def differences(a, b, path=()):
    """Paths at which two JSON-like values differ."""
    if isinstance(a, dict) and isinstance(b, dict):
        out = [path + (k,) for k in sorted(set(a) ^ set(b), key=str)]
        for k in sorted(set(a) & set(b), key=str):
            out += differences(a[k], b[k], path + (k,))
        return out
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        out = []
        for i, (x, y) in enumerate(zip(a, b)):
            out += differences(x, y, path + (i,))
        return out
    return [] if a == b else [path]


def _number(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def numerical_differences(a, b, path=(), worst=None):
    """differences() with numbers equal within PORT_RTOL (relative) and solver residuals (SOLVER_RESIDUALS) equal
    while both stay below PORT_RESIDUAL.  `worst` (a dict) receives the largest relative deviation and its path."""
    if isinstance(a, dict) and isinstance(b, dict):
        out = [path + (k,) for k in sorted(set(a) ^ set(b), key=str)]
        for k in sorted(set(a) & set(b), key=str):
            out += numerical_differences(a[k], b[k], path + (k,), worst)
        return out
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        out = []
        for i, (x, y) in enumerate(zip(a, b)):
            out += numerical_differences(x, y, path + (i,), worst)
        return out
    if a == b:
        return []
    if _number(a) and _number(b):
        if path and path[-1] in SOLVER_RESIDUALS:
            return [] if max(abs(a), abs(b)) <= PORT_RESIDUAL else [path]
        rel = abs(a - b) / max(abs(a), abs(b))
        if worst is not None and rel > worst.get('relative', 0.):
            worst.update(relative=rel, path=list(path))
        return [] if rel <= PORT_RTOL else [path]
    return [path]


def baseline_deviation(a, b):
    """Largest relative deviation between two baseline vectors; 0 where all values are equal, inf on a shape change."""
    import numpy as np
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.shape != b.shape:
        return float('inf')
    d = np.abs(a - b)
    with np.errstate(invalid='ignore', divide='ignore'):
        r = np.where(d == 0., 0., d / np.maximum(np.abs(a), np.abs(b)))
    return float(np.max(r)) if r.size else 0.


def column_index(columns, name):
    """Index of a state column by name; the schema has repeated names, so the name must occur exactly once."""
    hits = [i for i, c in enumerate(columns) if str(c) == name]
    if len(hits) != 1:
        raise KeyError('column %r occurs %d times' % (name, len(hits)))
    return hits[0]


def as_json(value):
    return json.loads(json.dumps(value, default=plain))


@dataclass(frozen=True)
class Kv7:
    g_total_nS: float
    vhalf_mV: float
    slope_mV: float


@dataclass(frozen=True)
class BuildSettings:
    aa_exchange_s: float = 600.          # somatic amino-acid exchange time used by every release scenario
    oxidant: float = None                # shared redox oxidant multiplier over the block (None: no schedule)
    kv7: Kv7 = None                      # None: release conductance and gate
    soma_current_pA: float = 0.          # constant current into the soma over the block


class Stop(Exception):
    """Raised by an observer to end an integration on purpose (first soma spike)."""


class Ready(Exception):
    def __init__(self, context):
        super().__init__('build information ready')
        self.context = context


class _Describe:
    def before_solve(self, context):
        raise Ready(context)


class Engine:
    """One loaded engine.  Load once per process with load()."""

    def __init__(self, candidate, model):
        import numpy as np
        self.np = np
        self.c, self.m = candidate, model
        self.api = model.api
        self.transport = model.api._branched28
        self._builds = {}

    # ---- options --------------------------------------------------------------------------------------------
    def options(self, start, end, protocol, settings):
        np = self.np
        sg = self.m.rt.rt.r.schedule([(start, end, 0., 1., 0.)])
        bio = dict(protocol['biological'], aa_exchange_s=float(settings.aa_exchange_s))
        opt, record = self.c.candidate_options(self.m, sg, bio)
        if settings.oxidant is not None:
            opt['shared_redox_schedule'] = [[start, end, 1., float(settings.oxidant), 1.]]
        if settings.kv7 is not None:
            opt['absolute_kcnq_parameters'] = replace(opt['absolute_kcnq_parameters'], g_total_nS=float(settings.kv7.g_total_nS))
            k = opt.get('kcnq_coupling_parameters')
            if k is None:
                k = self.api.KCNQCouplingParameters()
            opt['kcnq_coupling_parameters'] = replace(k, vhalf_mV=float(settings.kv7.vhalf_mV), slope_mV=float(settings.kv7.slope_mV))
        if settings.soma_current_pA:
            opt = self._soma_current(opt, float(settings.soma_current_pA))
        return sg, bio, opt, record

    def _soma_current(self, opt, current_pA):
        """Prepare the explicit current protocol again with a constant soma current (public transport function)."""
        np = self.np
        tr = self.transport
        schedule = np.asarray(opt['electrical_schedule'], float)
        bt = opt['branched_transport_parameters']
        ref = copy.deepcopy(bt.electrical_reference)
        prior = ref.pop('injection_protocol')
        if prior['mode'] != 'absolute_pA' or np.any(schedule[:, 2:]) or prior['input_schedule'] != schedule.tolist():
            raise ValueError('Release current protocol expected before a soma current is set')
        step = schedule.copy()
        step[:, 2] = current_pA
        # current_protocol reads and returns only these two entries (it deep-copies its whole input, and the shared
        # redox parameter object of the final options cannot be deep-copied).
        prepared = tr.current_protocol(dict(branched_transport_parameters=replace(bt, electrical_reference=ref),
                                            electrical_schedule=step), mode='absolute_pA')
        tr.validate_current_protocol(prepared['branched_transport_parameters'], prepared['electrical_schedule'])
        return dict(opt, branched_transport_parameters=prepared['branched_transport_parameters'],
                    electrical_schedule=prepared['electrical_schedule'])

    # ---- build information --------------------------------------------------------------------------------------
    def describe(self, protocol, settings=BuildSettings()):
        """Columns, schema, configuration, baseline and fingerprint of the build defined by these settings."""
        key = json.dumps(settings, sort_keys=True, default=plain) + json.dumps(protocol['biological'], sort_keys=True, default=plain)
        if key not in self._builds:
            sg, bio, opt, _ = self.options(0., 1., protocol, settings)
            try:
                self.api.run_integrated_neuron(sg, **opt, retain_dense_solver_output=False, solver_extension=_Describe())
            except Ready as ready:
                ctx = ready.context
            else:
                raise RuntimeError('host finished without reaching the solver')
            self.c.candidate_verify(ctx['config'], bio)
            self._builds[key] = dict(columns=[str(s) for s in ctx['state_columns']], schema=ctx['schema'],
                                     config=as_json(ctx['config']), base=self.np.asarray(ctx['base'], float).copy(),
                                     fingerprint=ctx['fingerprint'])
        return self._builds[key]

    def port(self, cp, protocol, source, target):
        """Checkpoint of the build `source` -> (checkpoint of build `target`, record).  Only differences explained by the changed settings
        are accepted: the exchange time changes one configuration value; the Kv7 settings change the host's rest
        closure entries (KV7_CONFIGURATION) and the KCNQ gate baseline columns (KV7_BASELINE)."""
        np = self.np
        a, b = self.describe(protocol, source), self.describe(protocol, target)
        if cp['fingerprint'] != a['fingerprint']:
            raise ValueError('checkpoint does not belong to the source build')
        if a['schema'] != b['schema'] or a['columns'] != b['columns']:
            raise ValueError('state layout differs between builds')
        allowed_config, allowed_columns = [], []
        if source.aa_exchange_s != target.aa_exchange_s:
            allowed_config.append(EXCHANGE_PATH)
        if source.kv7 != target.kv7:
            allowed_config += [(k,) for k in KV7_CONFIGURATION]
            allowed_columns += list(KV7_BASELINE)
        moved = [b['columns'][i] for i in np.flatnonzero(a['base'] != b['base'])]
        if not set(moved) <= set(allowed_columns):
            raise ValueError('baseline differences outside the changed settings: %s' % moved[:10])
        if moved:
            allowed_config += list(BASELINE_DIGESTS)
        changed = differences(a['config'], b['config'])
        stray = [p for p in changed if not any(p[:len(q)] == q for q in allowed_config)]
        if stray:
            raise ValueError('configuration differences outside the changed settings: %s' % stray[:10])
        out = copy.deepcopy(cp)
        out['fingerprint'] = b['fingerprint']
        for owner in ('endolysosome', 'lysosome', 'branched_transport'):
            out[owner] = copy.deepcopy(b['config'][owner])
        out['baseline_state'] = [float(v) for v in b['base']]
        assert out['state'] == cp['state'] and out['time_s'] == cp['time_s']
        record = as_json(dict(source=source, target=target, configuration_paths=[list(p) for p in changed],
                              baseline_columns=moved, source_fingerprint=a['fingerprint'], target_fingerprint=b['fingerprint']))
        return out, record

    # ---- one native block ---------------------------------------------------------------------------------------
    def run_block(self, protocol, settings, cp, start, end, out, hooks, *, sample_s=None, max_step_s=None,
                  derivative_adjustment=None, kcnq_current_off=False, nuclear_transport_adjustment=None, tdp_seeded_capture_schedule=None, record=None,
                  require_checks=True):
        """Integrate one block.  With require_checks=False a block whose native end-of-block checks fail is still
        saved and returned (status 'completed', info['checks_passed'] False) for the caller to judge."""
        np = self.np
        out = Path(out)
        out.mkdir(parents=True, exist_ok=False)
        sg, bio, opt, energy_record = self.options(start, end, protocol, settings)
        desc = dict(protocol, start_s=start, end_s=end, sample_s=protocol['sample_s'] if sample_s is None else sample_s,
                    max_step_s=protocol['max_step_s'] if max_step_s is None else max_step_s,
                    biological=bio, build=as_json(settings), solver_hooks=hooks.describe(),
                    kcnq_current_off=bool(kcnq_current_off), derivative_adjustment=None if derivative_adjustment is None else
                    getattr(derivative_adjustment, 'description', repr(derivative_adjustment)), record=record)
        if nuclear_transport_adjustment is not None:          # recorded only when used: unchanged records otherwise
            desc['nuclear_transport_adjustment'] = getattr(nuclear_transport_adjustment, 'description', repr(nuclear_transport_adjustment))
        if tdp_seeded_capture_schedule is not None:
            rows = np.asarray(tdp_seeded_capture_schedule, dtype=float)
            opt['tdp_seeded_capture_schedule'] = rows
            desc['tdp_seeded_capture_schedule'] = rows.tolist()
        save(out / 'protocol.json', desc)
        save(out / 'inputs.json', dict(options=opt, energy_record=energy_record, transport_arithmetic=self.m.arithmetic_record))
        hooks.attach(self, desc, bio, cp, out)
        progress = dict(count=0)

        def observer(checkpoint, nfev):
            progress['count'] += 1
            save(out / ('native_checkpoint_%04d.json' % progress['count']), checkpoint)

        begun = time.monotonic()
        status = 'completed'
        try:
            result = self.api.run_integrated_neuron(
                sg, **opt, checkpoint=cp, output_step_s=desc['sample_s'], max_step_s=desc['max_step_s'],
                rtol=protocol['rtol'], atol=protocol['atol'], solver_method='BDF', solver_sparse_jacobian=True,
                center_solver_coordinates=True, retain_dense_solver_output=False, solver_observer=observer,
                solver_extension=hooks, derivative_adjustment=derivative_adjustment, kcnq_current_off=bool(kcnq_current_off),
                **({} if nuclear_transport_adjustment is None else dict(nuclear_transport_adjustment=nuclear_transport_adjustment)))
        except Stop:
            status = 'stopped_by_observer'
            result = None
        wall = time.monotonic() - begun
        info = dict(hours=[start / 3600., end / 3600.], wall_seconds=wall, status=status, solves=hooks.solves,
                    jacobians=hooks.jacobian_count, observer=hooks.summary())
        hooks.finish()
        if result is None:
            save(out / 'stopped.json', info)
            return dict(status=status, checkpoint=None, info=info, folder=out)
        t, state = result['time_s'], result['state']
        if t[0] != start or t[-1] != end or not np.isfinite(state).all() or progress['count'] < 1:
            raise ArithmeticError('Incomplete block')
        if cp is not None and not np.array_equal(state[0], cp['state']):
            raise ValueError('Physical discontinuity at block boundary')
        ledgers = {k: result[k] for k in ('tdp_seeded_capture_cumulative', 'aggregate_primary_formation_cumulative')
                   if k in result}
        np.savez_compressed(out / 'trace.npz', time_s=t, state=state, columns=np.asarray(result['columns']), **ledgers)
        save(out / 'checkpoint.json', result['checkpoint'])
        save(out / 'config.json', result['config'])
        checks = {k: v for k, v in result.items() if k == 'checks' or k.endswith('_validation') or k == 'solver_settings'}
        save(out / 'checks.json', checks)
        values = checks['checks']
        passed = (len(values) == NATIVE_CHECKS and all(np.isfinite(v) and abs(v) <= CHECK_LIMIT for v in values.values())
                  and checks['branched_balance_validation']['status'] == 'pass')
        if require_checks and not passed:
            raise ArithmeticError('native end-of-block checks failed')
        mito = next(v['mitochondrial_renewal'] for v in result.values() if isinstance(v, dict) and 'mitochondrial_renewal' in v)
        save(out / 'summary.json', dict(start_s=start, end_s=end, rows=len(t), capacity_start=mito['capacity'][0],
                                        capacity_end=mito['capacity'][-1], native_observer_calls=progress['count'],
                                        solver_calls=hooks.solves, nfev=result['nfev'], integration_complete=True,
                                        stable_rest_accepted=False))
        save(out / 'sources.json', engine_sources())
        info.update(native_checks=len(values), checks_passed=bool(passed), artifacts={p.name: sha(p) for p in sorted(out.iterdir()) if p.is_file()})
        save(out / 'completed.json', info)
        print('COMPLETED', info['hours'], 'wall %.0f s' % wall, flush=True)
        return dict(status=status, checkpoint=result['checkpoint'], info=info, folder=out, result=result)


class Hooks:
    """Solver settings handed to the host (keyword solver_extension).

    jacobian_reuse_s / jacobian_reuse_mV: within one solver interval the complete Jacobian is recomputed when this
    much solver time has passed or the soma or process voltage has moved this much since the last one (both None:
    recomputed whenever the solver asks).  first_step_s: first solver step (None: SciPy's choice), used only when the
    block's maximum step is at least first_step_min_max_step_s.  increments: column names integrated as increments.
    watch: column names recorded at every accepted step.  stop_at_first_soma_crossing ends the block at the first
    upward crossing of 0 mV by the soma voltage.
    """
    SOMA_V, PROCESS_V = 'soma_voltage_mV', 'process_voltage_mV'

    def __init__(self, *, jacobian_reuse_s=None, jacobian_reuse_mV=None, first_step_s=None, first_step_min_max_step_s=0.,
                 increments=(), watch=(), stop_at_first_soma_crossing=False, label=''):
        self.reuse_s, self.reuse_mV = jacobian_reuse_s, jacobian_reuse_mV
        self.first_step_s, self.first_step_min_max = first_step_s, first_step_min_max_step_s
        self.increment_names, self.watch_names = tuple(increments), tuple(watch)
        self.stop_first = bool(stop_at_first_soma_crossing)
        self.label = label

    def describe(self):
        return dict(jacobian='complete signed physical forward (REST-NUM-003)', jacobian_reuse_s=self.reuse_s,
                    jacobian_reuse_mV=self.reuse_mV, first_step_s=self.first_step_s,
                    first_step_only_if_max_step_at_least_s=self.first_step_min_max, increments=list(self.increment_names),
                    watch=list(self.watch_names), stop_at_first_soma_crossing=self.stop_first, label=self.label)

    def attach(self, engine, desc, bio, cp, out):
        self.engine, self.desc, self.bio, self.cp, self.out = engine, desc, bio, cp, Path(out)
        self.solves, self.jacobian_count, self.jacobian_seconds = 0, 0, 0.
        self.rows, self.crossings, self.offset = [], [], None
        self.columns = None

    def summary(self):
        return dict(jacobians=self.jacobian_count, jacobian_seconds=self.jacobian_seconds, soma_crossings_s=self.crossings,
                    watched_rows=len(self.rows))

    def finish(self):
        """Save the watched rows (also after a stop)."""
        np = self.engine.np
        if self.watch_names and self.columns is not None:
            rows = np.array(self.rows) if self.rows else np.empty((0, 1 + len(self.watch_names)))
            np.savez_compressed(self.out / 'steps.npz', time_s=rows[:, 0], values=rows[:, 1:], names=np.asarray(self.watch_names))

    def _index(self, names):
        return [column_index(self.columns, n) for n in names]

    # ---- host calls ----------------------------------------------------------------------------------------------
    def before_solve(self, ctx):
        np = self.engine.np
        self.solves += 1
        self.offset = float(ctx['offset'])
        if self.solves == 1:
            self.columns = [str(s) for s in ctx['state_columns']]
            self.engine.c.check_layout(ctx['state_columns'], self.desc)
            self.engine.c.candidate_verify(ctx['config'], self.bio)
            save(self.out / 'schema.json', dict(columns=self.columns, schema=ctx['schema'], config=ctx['config'],
                                                baseline=ctx['base'], fingerprint=ctx['fingerprint']))
            initial = np.asarray(ctx['state'], float)
            if self.cp is not None and not np.array_equal(initial, self.cp['state']):
                raise ValueError('Restart changed physical state')
            # Solver coordinates may include the optional capture integral after all physical columns.
            rate = ctx['fun'](0., ctx['solver_state'] - np.asarray(ctx['anchor']))[:len(initial)]
            if not np.isfinite(rate).all():
                raise ArithmeticError('Nonfinite initial RHS')
            np.savez_compressed(self.out / 'initial_rhs.npz', time_s=self.offset, state=initial, rhs=rate)
            self.v_idx = self._index((self.SOMA_V, self.PROCESS_V))
            self.inc_idx = self._index(self.increment_names)
            self.watch_idx = self._index(self.watch_names)
            anchor = np.asarray(ctx['anchor'])
            if np.any(anchor[self.v_idx]) or np.any(anchor[self.watch_idx]):
                raise ValueError('voltages and watched columns must not be translated')
        self.context = ctx

    def jacobian(self, fun, atol, rtol, stats, anchor):
        np = self.engine.np
        # The host includes the tolerance of the capture quadrature only when needed.
        exact = self.engine.c.signed_jacobian.make_jacobian(fun, atol, rtol, stats, physical_offset=anchor)
        if self.reuse_s is None and self.reuse_mV is None:
            return exact
        box = dict(matrix=None, t=None, v=None)
        v_idx = self.v_idx

        def jac(t, y):
            v = y[v_idx]
            stale = box['matrix'] is None or (self.reuse_s is not None and abs(t - box['t']) >= self.reuse_s) or \
                (self.reuse_mV is not None and np.max(abs(v - box['v'])) >= self.reuse_mV)
            if stale:
                tic = time.perf_counter()
                box.update(matrix=exact(t, y), t=t, v=v.copy())
                self.jacobian_count += 1
                self.jacobian_seconds += time.perf_counter() - tic
            return box['matrix']
        return jac

    def first_step(self, duration):
        if self.first_step_s is None or self.desc['max_step_s'] < self.first_step_min_max:
            return None
        return min(float(self.first_step_s), float(duration))

    def shift(self, solver_state):
        if not self.inc_idx:
            return None
        s = self.engine.np.zeros_like(solver_state)
        s[self.inc_idx] = solver_state[self.inc_idx]
        return s

    def events(self, physical):
        if not (self.watch_idx or self.stop_first):
            return []
        state = dict(t=None, v=None)
        soma = self.v_idx[0]

        def observe(t, zz):
            # Called by solve_ivp once at the start and once after every accepted step; never changes the solution.
            if state['t'] is None or t != state['t']:
                y = physical(zz)
                if state['t'] is not None:
                    if self.watch_idx:
                        self.rows.append(self.engine.np.r_[self.offset + t, y[self.watch_idx]])
                    if state['v'] < 0. <= y[soma]:
                        self.crossings.append(float(self.offset + state['t'] + (t - state['t']) * (0. - state['v']) / (y[soma] - state['v'])))
                        if self.stop_first:
                            raise Stop
                state.update(t=t, v=y[soma])
            return 1.
        return [observe]

    def after_solve(self, ctx, sol):
        np = self.engine.np
        anchor = np.asarray(ctx['anchor'])
        offset = float(ctx['offset'])
        count = len(self.columns)
        physical = (sol.y.T + anchor)[:, :count]
        empty = np.empty((0, count))
        np.savez_compressed(self.out / ('raw_%04d.npz' % self.solves), time_s=offset + sol.t, state=physical,
                            depletion_s=offset + sol.t_events[0], soma_crossing_s=offset + sol.t_events[1],
                            process_event_s=offset + sol.t_events[2],
                            depletion_state=(sol.y_events[0] + anchor)[:, :count] if len(sol.y_events[0]) else empty,
                            process_event_state=(sol.y_events[2] + anchor)[:, :count] if len(sol.y_events[2]) else empty)
        save(self.out / ('solver_%04d.json' % self.solves), dict(success=bool(sol.success), message=sol.message, offset_s=offset,
                                                                  nfev=int(sol.nfev), njev=int(sol.njev), nlu=int(sol.nlu)))
        if sol.success and len(sol.t) and not len(sol.t_events[0]):
            np.savez_compressed(self.out / ('final_rhs_%04d.npz' % self.solves), time_s=offset + sol.t[-1], state=physical[-1],
                                rhs=ctx['fun'](sol.t[-1], sol.y[:, -1])[:count])


def engine_sources():
    out = {}
    for module in list(sys.modules.values()):
        f = getattr(module, '__file__', None)
        if f and Path(f).resolve().is_relative_to(ENGINE.resolve()):
            out[Path(f).resolve().relative_to(ENGINE.resolve()).as_posix()] = sha(f)
    return dict(sorted(out.items()))


def port_checkpoint(cp, built, exchange_s=600., record=None):
    """Reviewed metadata port of a release checkpoint to a build of this package; every state value is preserved.

    Accepted: a checkpoint of this build (same fingerprint), or one of the release configuration
    rest/configuration_1520h.json, whose configuration must become the current one by the reviewed changes in
    rest/portability.json and rest/engine_changes.json plus the exchange time of the build (release value 3600 s).

    Since 0.10.1 the values that the build solves numerically may differ from the release configuration in their
    last digits (other CPUs or BLAS/numpy kernels): numbers within PORT_RTOL, solver residuals below PORT_RESIDUAL
    and, when the baseline moved within PORT_RTOL, the baseline digests are accepted and the baseline of the build
    is used.  On the reference machine everything is equal and the checkpoint is ported exactly as in 0.10.0.
    `record` (a dict) receives the deviations found."""
    import numpy as np
    if cp['fingerprint'] == built['fingerprint']:
        assert cp['state_schema'] == built['schema'] and np.array_equal(cp['baseline_state'], built['base'])
        return copy.deepcopy(cp)
    original = read(ASSETS / 'configuration_1520h.json')
    old = hashlib.sha256(json.dumps(original, sort_keys=True).encode()).hexdigest()
    assert cp['fingerprint'] == old, 'unknown checkpoint configuration'
    assert cp['state_schema'] == built['schema']
    base_dev = baseline_deviation(cp['baseline_state'], built['base'])
    assert base_dev <= PORT_RTOL, 'baseline of the build differs from the checkpoint by %g (relative)' % base_dev
    expected = copy.deepcopy(original)
    changes = [dict(path=c['path'], old=c['old'], new=c['new']) for name in ('portability.json', 'engine_changes.json')
               for c in read(ASSETS / name)['configuration_changes']]
    if exchange_s != RELEASE_AA_EXCHANGE_S:
        changes.append(dict(path=list(EXCHANGE_PATH), old=RELEASE_AA_EXCHANGE_S, new=float(exchange_s)))
    for item in changes:
        cursor = expected
        for k in item['path'][:-1]:
            cursor = cursor[k]
        key = item['path'][-1]
        assert cursor[key] == item['old'], item['path']
        value = item['new']
        if isinstance(value, str):
            for token, folder in (('{PACKAGE}', ROOT), ('{RUNTIME}', ENGINE)):
                if value.startswith(token):
                    value = str(folder / value[len(token):].lstrip('\\/').replace('\\', '/'))
        cursor[key] = value
    current = as_json(built['config'])
    worst = {}
    allowed = list(BASELINE_DIGESTS) if base_dev > 0. else []
    stray = [p for p in numerical_differences(expected, current, worst=worst) if not any(p[:len(q)] == q for q in allowed)]
    assert not stray, 'unreviewed configuration change: %s' % stray[:10]
    within = differences(expected, current)
    out = copy.deepcopy(cp)
    out['fingerprint'] = built['fingerprint']
    for owner in ('endolysosome', 'lysosome', 'branched_transport'):
        assert cp[owner] == original[owner]
        out[owner] = copy.deepcopy(built['config'][owner])
    if base_dev > 0.:
        out['baseline_state'] = [float(v) for v in built['base']]
    assert out['state'] == cp['state'] and (base_dev > 0. or out['baseline_state'] == cp['baseline_state'])
    if record is not None:
        record.update(exact=not within and base_dev == 0., configuration_paths_within_tolerance=[list(p) for p in within],
                      configuration_max_relative=worst.get('relative', 0.), configuration_max_relative_path=worst.get('path'),
                      baseline_max_relative=base_dev, port_rtol=PORT_RTOL, solver_residual_limit=PORT_RESIDUAL)
    return out


def load(audit=True, allowed=()):
    """Load the engine in this process.  With audit=True, reading the private workspace or files of the package
    outside engine/, rest/, experiments/ and the given folders raises."""
    sys.path[:0] = [str(REVIEW), str(ENGINE)]
    if audit:
        folders = (ENGINE, ASSETS, ROOT / 'experiments') + tuple(Path(p) for p in allowed)
        permitted = tuple(str(Path(p).resolve()).replace('\\', '/').lower() + '/' for p in folders)
        root = str(ROOT).replace('\\', '/').lower() + '/'
        private = ('e:/data_als/', 'd:/als/')

        def guard(event, args):
            if event == 'open' and args and isinstance(args[0], (str, os.PathLike)):
                value = os.path.abspath(args[0]).replace('\\', '/').lower()
                if value.startswith(private) or (value.startswith(root) and not value.startswith(permitted)
                                                 and '/outputs/' not in value):
                    raise RuntimeError('read outside the engine: ' + value)
        sys.addaudithook(guard)
    import run_candidate as candidate
    model = candidate.drv.load_model()
    import numba
    if numba.config.DISABLE_JIT:
        raise RuntimeError('real Numba JIT is required')
    return Engine(candidate, model)
