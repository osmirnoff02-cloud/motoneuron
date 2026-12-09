"""Experiment 04: TDP-43 leaves the nucleus through the pore (passive leak).

[claude] 2026-12-09, r2 the same day (a stage with the rule off records no loss scale), public name
experiments/tdp43-nuclear-leak/run_experiment.py.  Revision of the Experiment 03
driver of this package (sha256 b34b39b4c64ac75996cda12d11e4159aaecc3225f4df2a293901fe087aaf10af) with the commands of
the research driver of the leak experiment:
  1. leak:H0:H:FACTOR    branch that leaves the control at H0 hours, up to H hours.  The passive pore permeability of
                         TDP-43 alone (passive_TDP_permeability_s_inv, index 17 of the nuclear-transport parameter
                         vector) is multiplied by FACTOR (> 1) through the engine keyword nuclear_transport_adjustment,
                         which the host applies only to the vector handed to the finish call of the nuclear-transport
                         block.  Ran, competitor cargo, carriers and the RNA/ribosome transport block keep the native
                         vector.  Label leakxFh..
  2. leakrule:FACTOR     right-hand side at the ported start state with the leak off and on (no integration): only the
                         free cytoplasmic and nuclear TDP-43 pools of the block, its two passive TDP-43 counters and
                         nuclear_intact_TDP_fraction may change; the counters scale by FACTOR; FACTOR 1 must give
                         bitwise equal right-hand sides.
TDP-43 production, autoregulation, clearance and the aggregation chain are untouched.  No aggregation is added and no
partner protein is trapped.  Scenario calculation, no human calibration.

Text of the parent driver:

Experiment 03: STMN2 under reduced TDP-43 production, and its return.

[claude] 2026-12-09, public name experiments/tdp43-stmn2-recovery/run_experiment.py.  Revision of the Experiment 02
driver of this package (sha256 db2784ce89a04f6f0d79c41efa637c82942fb79c5ef2939008c282e6638bac56) with the changes that the
research driver of the STMN2 experiment made to the 0.9.0-based Experiment 02 driver:
  1. loss:H0:H[:SCALE]   share of the gross TARDBP precursor transcription that is removed (default 0.5 as in
                         Experiment 02; 0.75 leaves a quarter of the production).  Branch label lossh.. for 0.5
                         (the name of Experiment 02) and losspNNh.. otherwise.
  2. return:H0:HR:H      the half-production branch that left the control at H0 continues from its state at HR
                         hours with the rule off (production back to normal) up to H hours.  Label returnh..h..
  3. rule:SCALE          right-hand side at the ported start state with the rule off and on (no integration): only
                         TARDBP_precursor_RNA may change, by -SCALE * gross transcription; SCALE 0 must give bitwise
                         equal right-hand sides.
All other commands, the build, the numerics and the checks are those of Experiment 02 (text below).

Text of the parent driver:

Experiment 02: reduced TDP-43 production -> KCNQ2 mis-splicing -> firing threshold.

[claude] 2026-12-08, public name experiments/tdp43-kcnq2-threshold/run_experiment.py (r2: label of the saved right-hand side).  Port of the Experiment 02
driver of 2026-12-07/08 to the explicit engine interface of rest_model.py: no function of the engine is replaced at
run time, the build information comes from the host's before_solve hook, state columns are addressed by name.
Commands, stage names and record files are those of the earlier driver, so extract_reference.py and
check_reproduction.py read the output unchanged.

Usage, from the package root (Python 3.12, requirements-lock.txt); WORK is a new folder outside the package:

  python -I -B -X utf8 experiments/tdp43-kcnq2-threshold/run_experiment.py .
      experiments/tdp43-kcnq2-threshold/start/checkpoint_rest_2528h.json
      experiments/tdp43-kcnq2-threshold/start/final_rhs_rest_2528h.npz
      WORK TAG G_NS VHALF_MV SLOPE_MV PMAX COMMAND [COMMAND ...]

  TAG                  name of the variant folder inside WORK (g2_release and g5_release in the reference);
  G_NS                 scenario Kv7/KCNQ conductance (release value 0.05 nS);
  VHALF_MV SLOPE_MV    steady-state gate of the KCNQ coupling (release values -27.3966 and 11.7788 mV);
  PMAX                 ceiling of the open probability, applied as G_NS * PMAX (1 in the reference).

Commands (several can be given; they run in order, every stage in its own new folder, nothing is replaced):
  check              build check; right-hand side at the start state with the loss rule off and on (no
                     integration); 60 s with the rule on;
  control:H          rest history of the scenario build from the start state up to H hours after it (first hour
                     with 60 s output, then blocks ending at day boundaries);
  loss:H0:H          TDP-43 loss branch that leaves the control at H0 hours, up to H hours;
  probe:ctl:H        threshold search from the control state at H hours;
  probe:loss:H0:H    the same from the loss branch that started at H0, state at H hours.

Settings of the scenario build (rest_model.BuildSettings)
  1. Kv7/KCNQ conductance and gate: BuildSettings.kv7.  The host rebuilds everything derived from them (rest closure
     of the pump and of the passive conductances, fixed voltage offset, reference gate values in the baseline).  The
     start checkpoint (release rest point 2528 h) moves to the scenario build by Engine.port, which accepts only the
     configuration entries and baseline gate columns that belong to the Kv7 settings; the state vector is not edited.
  2. Soma current step of a probe: BuildSettings.soma_current_pA (release current protocol prepared again with the
     step; absolute pA).
Rules at run time (host keywords)
  3. TDP-43 loss: derivative_adjustment, applied just before the branched-transport finish.  The gross regulated
     transcription of the TARDBP precursor is halved:
       d[TARDBP_precursor_RNA] -= 0.5 * (d[TARDBP_precursor_RNA] + max(TARDBP_precursor_RNA, 0) / precursor_processing_s).
     Processing, protein clearance, nuclear transport and autoregulation are untouched.  The Jacobian is a finite
     difference of the same right-hand side, so it contains the rule.
  4. Kv7 current off (arm 'block' of a threshold search): kcnq_current_off=True; same build, same rest closure.

Threshold search (probe): 300 s at rest from the history state, separately for the arms 'control' (channel working)
and 'block' (Kv7 current off); then bisection of the lowest 0.5 s soma current step that gives a spike, to a bracket
of 0.02 pA.  A probe ends at the first upward crossing of 0 mV by the soma voltage or at the end of the step.  After
the search one complete 0.5 s run at the firing bound of each arm gives the spike count and the native end-of-block
checks; probes stopped at the first spike have no such checks.

Numerics (rest_model.Hooks): release tolerances (rtol 3e-9, sealed atol vector), BDF, complete signed forward
Jacobian of the release, reused until the soma or process voltage has moved by 7.5 mV or one model hour has passed;
first step 1 s when the largest step is at least 5 s; the history counters in INCREMENTS are integrated as
increments.  History blocks: 24 h, output step 300 s, largest step 600 s.

Scenario calculation for one parameter set; not a measurement and not a human calibration.
"""
import os
import sys
import json
import time
import math
import ctypes
import hashlib
import datetime
import traceback
from pathlib import Path

for _key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_key] = '1'

REL = Path(sys.argv[1]).resolve()
CPF = Path(sys.argv[2]).resolve()
RHSF = Path(sys.argv[3]).resolve()
WORK = Path(sys.argv[4]).resolve()
TAG = sys.argv[5]
G_NOMINAL = float(sys.argv[6])
VHALF, SLOPE, PMAX = float(sys.argv[7]), float(sys.argv[8]), float(sys.argv[9])
G = G_NOMINAL * PMAX              # conductance the model receives; its gate saturates at 1
STAGES = sys.argv[10:]
assert TAG and TAG.replace('_', '').replace('-', '').isalnum()
assert math.isfinite(VHALF) and math.isfinite(SLOPE) and SLOPE > 0. and 0. < PMAX <= 1.
COMMANDS = [tuple(_s.split(':')) for _s in STAGES]
assert COMMANDS and all(_c[0] in ('check', 'control', 'loss', 'probe', 'return', 'rule', 'leak', 'leakrule') for _c in COMMANDS), STAGES
assert WORK != REL and REL not in WORK.parents, 'give a work folder outside the package'
assert math.isfinite(G) and G >= 0.

NATIVE_G, NATIVE_F = .05, .025
NATIVE_VHALF, NATIVE_SLOPE = -27.3966, 11.7788
GATE = dict(tag=TAG, g_nominal_nS=G_NOMINAL, open_probability_ceiling=PMAX, g_total_nS=G, vhalf_mV=VHALF, slope_mV=SLOPE,
            native_vhalf_mV=NATIVE_VHALF, native_slope_mV=NATIVE_SLOPE)
T0 = 2528 * 3600.
PRE_S, STEP_S = 300., .5
ARMS = ('control', 'block')
TOL_PA = .02                      # final width of a rheobase bracket
START_BRACKET = (10., 25.)        # silent / firing in the 24 h experiment on 0.8.0; verified, not assumed
MAX_PA = 800.
LOSS_SCALE = .5
LOSS = dict(scale=LOSS_SCALE)     # share removed by the rule; set by loss:H0:H:SCALE and rule:SCALE
SOMA_V, PROCESS_V, TARDBP = 'soma_voltage_mV', 'process_voltage_mV', 'TARDBP_precursor_RNA'
GATES = ('KCNQ_soma_gate', 'KCNQ_process_gate')
# history counters that the solver integrates as increments (amount ledgers and cumulative exchange counters)
INCREMENTS = ('Ca_exchange_amount_uM_um3', 'ATP_exchange_amount_uM_um3', 'ADP_exchange_amount_uM_um3', 'AMP_exchange_amount_uM_um3',
              'process_Na_axial_amount_uM_um3', 'process_K_axial_amount_uM_um3', 'branched_reaction_amount_Ca_delta_uM',
              'branched_reaction_amount_ATP_uM', 'branched_reaction_amount_ADP_uM', 'branched_reaction_amount_AMP_uM',
              'branched_reaction_amount_Na_i_uM', 'branched_reaction_amount_K_i_uM', 'local_translation_AA_from_soma_uM',
              'local_translation_AA_to_soma_uM', 'local_translation_GTP_from_soma_uM', 'local_translation_GTP_to_soma_uM',
              'local_translation_GDP_from_soma_uM', 'local_translation_GDP_to_soma_uM', 'maintenance_AA_exported_uM',
              'shared_redox_GSH_synthesized', 'shared_supply_soma_GSH_synthesized', 'shared_supply_local_AA_each_external_net',
              'shared_supply_soma_AA_each_external_net', 'shared_supply_AA_triplets_returned_axon',
              'shared_supply_AA_triplets_returned_soma', 'mito_host_AA_net_soma_uM', 'mito_host_AA_net_process_uM',
              'mito_host_GTP_soma_uM', 'mito_host_GTP_process_uM', 'mito_host_ATP_soma_uM', 'mito_host_ATP_process_uM',
              'mito_host_ATP_terminal_uM')
# electrical log per accepted solver step: voltages and gates, ions, KCNQ gates, working channel pools
LOG = ('soma_voltage_mV', 'soma_m', 'soma_h', 'soma_n', 'soma_w', 'soma_VG_gate', 'soma_SK_gate', 'process_voltage_mV', 'process_m',
       'process_h', 'process_n', 'process_w', 'process_VG_gate', 'process_SK_gate', 'soma_Na_i_uM', 'soma_K_i_uM', 'soma_Na_o_uM',
       'soma_K_o_uM', 'process_Na_i_uM', 'process_K_i_uM', 'process_Na_o_uM', 'process_K_o_uM', 'KCNQ_soma_gate',
       'KCNQ_process_gate', 'KCNQ_WT_soma_surface', 'KCNQ_delta_soma_surface', 'KCNQ_WT_process_surface',
       'KCNQ_delta_process_surface')
WATCH = ('soma_voltage_mV', 'process_voltage_mV', 'KCNQ_soma_gate', 'KCNQ_process_gate', 'nuclear_intact_TDP_fraction',
         'TARDBP_precursor_RNA', 'TARDBP_nuclear_mature_RNA', 'KCNQ_WT_RNA', 'KCNQ_delta_RNA', 'KCNQ_WT_soma_surface',
         'KCNQ_WT_process_surface', 'KCNQ_delta_soma_surface', 'KCNQ_delta_process_surface')
JAC_REFRESH_S, JAC_REFRESH_MV = 3600., 7.5
HOUR = 3600.


def stamp():
    return datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=3))).strftime('%Y%m%dT%H%M%S')


def clock():
    return datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=3))).isoformat(timespec='seconds')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def jread(path):
    return json.loads(Path(path).read_bytes())


GDIR = WORK / TAG
GDIR.mkdir(parents=True, exist_ok=True)
LOG_FILE = open(GDIR / ('log_' + '-'.join(STAGES).replace(':', '_') + '_' + stamp() + '.txt'), 'x', encoding='utf8', buffering=1)
sys.stdout = sys.stderr = LOG_FILE     # a model module reconfigures stdout at import; a detached process has no console
try:
    ctypes.windll.kernel32.SetThreadExecutionState(0x80000001)   # keep the machine awake while this process lives
except Exception:
    pass
print('START', clock(), 'pid', os.getpid(), 'gate', json.dumps(GATE), 'stages', STAGES, 'python', sys.executable, flush=True)

# ---- start files are read before the engine (and its audit hook) is loaded --------------------------------------
cp_raw = jread(CPF)
CP_SHA = sha(CPF)
import numpy as np
with np.load(RHSF, allow_pickle=False) as _f:
    SAVED_RHS = dict(state=_f['state'].copy(), rhs=_f['rhs'].copy(), time_s=float(_f['time_s']))
RHS_SHA = sha(RHSF)
assert cp_raw['time_s'] == T0 == SAVED_RHS['time_s'] and np.array_equal(cp_raw['state'], SAVED_RHS['state'])
DRIVER = dict(path=str(Path(__file__).resolve()), sha256=sha(__file__))
RM_SHA = sha(REL / 'rest_model.py')

sys.path.insert(0, str(REL))
import rest_model as rm
t_load = time.monotonic()
engine = rm.load(allowed=(WORK,))
protocol = rm.read(rm.ASSETS / 'protocol.json')
import scipy
import numba
ENV = dict(python=sys.version, numpy=np.__version__, scipy=scipy.__version__, numba=numba.__version__,
           package=str(REL), rest_model_sha256=RM_SHA, checkpoint=str(CPF), checkpoint_sha256=CP_SHA,
           saved_rhs=str(RHSF), saved_rhs_sha256=RHS_SHA, driver=DRIVER)
print('model loaded in %.0f s' % (time.monotonic() - t_load), clock(), flush=True)

# ---- builds and the start checkpoint ------------------------------------------------------------------------------
t_build = time.monotonic()
NATIVE = rm.BuildSettings()
SCENARIO = rm.BuildSettings(kv7=rm.Kv7(G, VHALF, SLOPE))
built0 = engine.describe(protocol, NATIVE)
built = engine.describe(protocol, SCENARIO)
COLUMNS = built['columns']
assert COLUMNS == built0['columns'] and len(COLUMNS) == 4727


def col(name):
    return rm.column_index(COLUMNS, name)


config0, config = built0['config'], built['config']
assert config0['absolute_kcnq']['parameters']['g_total_nS'] == NATIVE_G and config0['absolute_kcnq']['parameters']['replace_slow_fraction'] == NATIVE_F
assert config0['kcnq_coupling']['vhalf_mV'] == NATIVE_VHALF and config0['kcnq_coupling']['slope_mV'] == NATIVE_SLOPE
assert config['absolute_kcnq']['parameters']['g_total_nS'] == G and config['absolute_kcnq']['parameters']['replace_slow_fraction'] == NATIVE_F
assert config['kcnq_coupling']['vhalf_mV'] == VHALF and config['kcnq_coupling']['slope_mV'] == SLOPE
BASE_OLD, BASE_NEW = built0['base'], built['base']
for _v, _g in zip((SOMA_V, PROCESS_V), GATES):
    assert BASE_NEW[col(_v)] == BASE_OLD[col(_v)]
    assert np.isclose(BASE_NEW[col(_g)], 1. / (1. + math.exp(-(BASE_NEW[col(_v)] - VHALF) / SLOPE)), rtol=1e-12, atol=0.)
    assert np.isclose(BASE_OLD[col(_g)], 1. / (1. + math.exp(-(BASE_OLD[col(_v)] - NATIVE_VHALF) / NATIVE_SLOPE)), rtol=1e-12, atol=0.)
cp0 = rm.port_checkpoint(cp_raw, built0)                   # reviewed release port; every state preserved
cp_g, PORT = engine.port(cp0, protocol, NATIVE, SCENARIO)  # scenario build; every state preserved
NUC_TAU_S = float(config['nucleus']['precursor_processing_s'])
assert NUC_TAU_S == 300.
BUILD = dict(author='claude', msk=clock(), g_total_nS=G, gate=GATE, replace_slow_fraction=NATIVE_F, environment=ENV,
             kcnq_coupling=config['kcnq_coupling'], native_kcnq_coupling=config0['kcnq_coupling'],
             baseline_voltage_mV=[float(BASE_NEW[col(SOMA_V)]), float(BASE_NEW[col(PROCESS_V)])],
             baseline_gate_values=dict(native=[float(BASE_OLD[col(g)]) for g in GATES], new=[float(BASE_NEW[col(g)]) for g in GATES]),
             native_fingerprint=built0['fingerprint'], fingerprint=built['fingerprint'], port=PORT,
             configuration_difference_top_keys=sorted({str(p[0]) for p in PORT['configuration_paths']}),
             increments=list(INCREMENTS), log_columns=list(LOG), build_seconds=time.monotonic() - t_build)
rm.save(GDIR / ('build_' + stamp() + '.json'), BUILD)
print('BUILD g', G, 'fingerprint', built['fingerprint'][:12], 'native', built0['fingerprint'][:12],
      'config differences', len(PORT['configuration_paths']), BUILD['configuration_difference_top_keys'],
      'baseline changed', PORT['baseline_columns'], flush=True)


# ---- run-time rule and solver settings -----------------------------------------------------------------------------
class Rule:
    """derivative_adjustment of the host: counts right-hand-side evaluations; with loss=True applies the TDP-43 rule."""

    def __init__(self, loss):
        self.loss, self.calls, self.loss_calls, self.gross = bool(loss), 0, 0, None
        self.scale = float(LOSS['scale'])
        self.column = col(TARDBP)
        self.description = ('TDP-43 loss: d[%s] -= %g * (d + max(x, 0) / %g s)' % (TARDBP, self.scale, NUC_TAU_S)) if loss else \
            'counter only (no change of the derivative)'

    def __call__(self, full_state, derivative):
        self.calls += 1
        if self.loss:
            i = self.column
            gross = derivative[i] + max(full_state[i], 0.) / NUC_TAU_S
            if not gross >= -1e-12:
                raise ArithmeticError('Invalid gross TARDBP transcription')
            derivative[i] -= self.scale * gross
            self.loss_calls += 1
            self.gross = float(gross)


# ---- TDP-43 leak through the pore: passive permeability of TDP-43 alone, in the nuclear-transport finish call -----
NCT_OFF = int(config['nuclear_transport_offset'])
NCT_NAMES = {0: 'nct_TDP_c_uM_cyt_equiv', 1: 'nct_TDP_n_uM_cyt_equiv',
             29: 'nct_passive_TDP_in_uM_cyt_equiv', 30: 'nct_passive_TDP_out_uM_cyt_equiv'}
for _k, _n in NCT_NAMES.items():
    assert col(_n) == NCT_OFF + _k, (_k, _n)
NCT_V17 = float(config['nuclear_transport']['passive_TDP_permeability_s_inv'])
NUCLEAR_FRACTION = 'nuclear_intact_TDP_fraction'
LEAK_COLUMNS = sorted([col(NUCLEAR_FRACTION)] + [col(_n) for _n in NCT_NAMES.values()])
LEAK = dict(factor=1.)


class Leak:
    """nuclear_transport_adjustment of the host: the vector of the finish call with index 17 multiplied by factor."""

    def __init__(self, factor):
        self.factor, self.calls = float(factor), 0
        self.description = ('TDP-43 leak: passive_TDP_permeability_s_inv (index 17 of the nuclear-transport vector) '
                            '%r -> %r s^-1 in the finish call of the nuclear-transport block' % (NCT_V17, NCT_V17 * self.factor))

    def __call__(self, v):
        assert v[17] == NCT_V17
        v = v.copy()
        v[17] = NCT_V17 * self.factor
        self.calls += 1
        return v


print('LEAK hook: nuclear-transport offset', NCT_OFF, 'native passive TDP-43 permeability', NCT_V17,
      'columns that may change', [COLUMNS[i] for i in LEAK_COLUMNS], flush=True)


class ExperimentHooks(rm.Hooks):
    """Release solver settings of Experiment 02 plus the checks of each solver interval."""

    def __init__(self, current_pA, dry, stop_on_spike, label):
        super().__init__(jacobian_reuse_s=JAC_REFRESH_S, jacobian_reuse_mV=JAC_REFRESH_MV, first_step_s=1.,
                         first_step_min_max_step_s=5., increments=INCREMENTS, watch=LOG,
                         stop_at_first_soma_crossing=stop_on_spike, label=label)
        self.current_pA, self.dry = float(current_pA), bool(dry)

    def before_solve(self, ctx):
        super().before_solve(ctx)
        assert ctx['fingerprint'] == built['fingerprint']
        assert np.array_equal(ctx['electrical_row'][2:], [self.current_pA, 0.])
        if self.dry:
            raise rm.Stop


def run_stage(name, cp, start, end, sample_s, max_step_s, *, current_pA=0., block=False, stop_on_spike=False, dry=False,
              note='', loss=False, leak=False):
    """One native block.  Returns (work folder, record)."""
    work = GDIR / name
    settings = rm.BuildSettings(kv7=SCENARIO.kv7, soma_current_pA=float(current_pA))
    hooks = ExperimentHooks(current_pA, dry, stop_on_spike, name)
    rule = Rule(loss)
    adjust = Leak(LEAK['factor']) if leak else None
    experiment = dict(author='claude', date='2026-12-09', plan_ids=['N07.1.1', 'N07.2.1', 'N10.2.1', 'N10.2.3'], stage=name, note=note, gate=GATE,
                      g_total_nS=G, native_g_total_nS=NATIVE_G, replace_slow_fraction=NATIVE_F,
                      kcnq_blocked_at_run_time=bool(block), soma_current_pA=float(current_pA),
                      tdp_loss=dict(on=bool(loss), scale=rule.scale if loss else None, column=TARDBP, precursor_processing_s=NUC_TAU_S,
                                    rule=rule.description),
                      tdp_leak=dict(on=bool(leak), factor=LEAK['factor'] if leak else 1., native_value_s_inv=NCT_V17,
                                    parameter='passive_TDP_permeability_s_inv (index 17 of the nuclear-transport vector), '
                                              'only in its finish call'),
                      stop_at_first_soma_crossing=bool(stop_on_spike), increments=list(INCREMENTS),
                      jacobian_refresh_s=JAC_REFRESH_S, jacobian_voltage_refresh_mV=JAC_REFRESH_MV,
                      parent_checkpoint_fingerprint=cp['fingerprint'], root_checkpoint_sha256=CP_SHA, driver=DRIVER)
    begun = time.monotonic()
    result = engine.run_block(protocol, settings, cp, start, end, work, hooks, sample_s=sample_s, max_step_s=max_step_s,
                              derivative_adjustment=rule, kcnq_current_off=bool(block), nuclear_transport_adjustment=adjust,
                              record=experiment, require_checks=False)
    status = result['status']
    if status == 'stopped_by_observer':
        status = 'dry' if dry else 'stopped_at_first_soma_crossing'
    rows = np.array(hooks.rows) if hooks.rows else np.empty((0, 1 + len(LOG)))
    record = dict(author='claude', msk=clock(), stage=name, status=status, g_total_nS=G, gate=GATE, kcnq_blocked=bool(block),
                  soma_current_pA=float(current_pA), start_s=start, end_s=end, wall_seconds=time.monotonic() - begun,
                  rhs_calls=rule.calls, jacobians=hooks.jacobian_count, jacobian_seconds=hooks.jacobian_seconds,
                  solver_calls=hooks.solves, accepted_steps=int(len(rows)), soma_crossings_s=list(hooks.crossings),
                  fingerprint=built['fingerprint'], tdp_loss_on=bool(loss), tdp_loss_calls=int(rule.loss_calls),
                  tdp_loss_last_gross_transcription=rule.gross, tdp_loss_scale=rule.scale if loss else None,
                  tdp_leak_on=bool(leak), tdp_leak_factor=adjust.factor if leak else 1., tdp_leak_calls=adjust.calls if leak else 0)
    assert (rule.loss_calls > 0) == bool(loss), (loss, rule.loss_calls)
    assert (record['tdp_leak_calls'] > 0) == bool(leak), (leak, record['tdp_leak_calls'])
    if len(rows):
        sv, pv = 1 + LOG.index(SOMA_V), 1 + LOG.index(PROCESS_V)
        record.update(soma_voltage_first_last_max_mV=[float(rows[0, sv]), float(rows[-1, sv]), float(rows[:, sv].max())],
                      process_voltage_first_last_max_mV=[float(rows[0, pv]), float(rows[-1, pv]), float(rows[:, pv].max())],
                      last_step_time_s=float(rows[-1, 0]))
    if status == 'completed':
        checks = jread(work / 'checks.json')
        values = checks['checks']
        bad = {k: v for k, v in values.items() if not (math.isfinite(v) and abs(v) <= rm.CHECK_LIMIT)}
        native_crossings = []
        for raw_path in sorted(work.glob('raw_*.npz')):
            with np.load(raw_path, allow_pickle=False) as raw:
                native_crossings.extend(float(v) for v in raw['soma_crossing_s'])
        record.update(native_checks=len(values), native_checks_max_abs=float(max(abs(v) for v in values.values())),
                      native_checks_above_5e_5=bad, branched_balance_validation=checks['branched_balance_validation']['status'],
                      native_soma_crossings_s=native_crossings, solver=[jread(p) for p in sorted(work.glob('solver_*.json'))],
                      checkpoint_sha256=sha(work / 'checkpoint.json'))
        record['crossing_counts_agree'] = len(native_crossings) == len(hooks.crossings)
    rm.save(work / 'record.json', record)
    print('STAGE', name, status, 'wall %.0f s' % record['wall_seconds'], 'rhs', record['rhs_calls'], 'jac', record['jacobians'],
          'steps', record['accepted_steps'], 'crossings', len(record['soma_crossings_s']), clock(), flush=True)
    return work, record


def finished(name):
    """An earlier completed stage with this name (same build), or None."""
    work = GDIR / name
    if (work / 'record.json').is_file():
        record = jread(work / 'record.json')
        assert record['fingerprint'] == built['fingerprint'] and record['g_total_nS'] == G
        return work, record
    return None


def fresh_name(name):
    """A stage folder that failed before its record is kept; the retry gets a new name."""
    k, candidate = 1, name
    while (GDIR / candidate).exists():
        k += 1
        candidate = '%s-r%d' % (name, k)
    return candidate


def stage(name, *args, **kwargs):
    """Reuse the latest finished attempt of this stage, otherwise run it in a new folder."""
    for candidate in ['%s-r%d' % (name, k) for k in range(20, 1, -1)] + [name]:
        done = finished(candidate)
        if done:
            print('REUSE', candidate, done[1]['status'], flush=True)
            return done
    return run_stage(fresh_name(name), *args, **kwargs)


def accepted(record):
    return (record['status'] == 'completed' and not record['native_checks_above_5e_5']
            and record['branched_balance_validation'] == 'pass')


def pa_tag(current):
    return ('%.6f' % current).rstrip('0').rstrip('.').replace('.', 'p').replace('-', 'm')


def hname(h):
    assert float(h) == int(h) and 0 <= h < 100000
    return 'h%05d' % int(h)


def loss_label(scale, h0):
    """Branch label; the half-production branch keeps its Experiment 02 name."""
    if scale == .5:
        return 'loss%s' % hname(h0)
    text = '%g' % scale
    assert text.startswith('0.') and text[2:].isdigit()
    return 'lossp%s%s' % (text[2:], hname(h0))


def leak_label(factor, h0):
    text = ('%g' % factor).replace('.', 'p')
    assert text.replace('p', '').isdigit()
    return 'leakx%s%s' % (text, hname(h0))


def show(label, h, cp):
    z = cp['state']
    print('STATE', label, 'h', h, ' '.join('%s=%.9g' % (n, z[col(n)]) for n in WATCH), flush=True)


def history(label, cp, h_from, h_to, loss, leak=False):
    """Blocks from h_from to h_to hours after 2528 h.  Returns the last checkpoint or None."""
    assert cp['time_s'] == T0 + h_from * HOUR
    h = float(h_from)
    while h < h_to - 1e-9:
        if label == 'ctl' and h == 0.:
            nxt, sample, largest = 1., 60., 75.          # relaxation after the change of the build; settle numerics of the probes
        else:
            nxt = min(float(h_to), (math.floor(h / 24. + 1e-9) + 1) * 24.)
            sample, largest = 300., 600.                 # numbers of the accepted long rest run
        work, record = stage('%s-%s-%s' % (label, hname(h), hname(nxt)), cp, T0 + h * HOUR, T0 + nxt * HOUR, sample, largest,
                             loss=loss, leak=leak, note='history %s, hours %g-%g after 2528 h' % (label, h, nxt))
        if not accepted(record):
            print('STOP: block not accepted', label, h, nxt, record.get('native_checks_above_5e_5'),
                  record.get('branched_balance_validation'), flush=True)
            return None
        cp = jread(work / 'checkpoint.json')
        assert cp['time_s'] == T0 + nxt * HOUR
        show(label, nxt, cp)
        h = nxt
    return cp


def checkpoint_at(label, h, root):
    """Checkpoint of a finished history block that ends at hour h (the ported root for the control at hour 0)."""
    if label == 'ctl' and h == 0:
        return root
    found = []
    for folder in sorted(GDIR.glob('%s-h*-%s*' % (label, hname(h)))):
        parts = folder.name[len(label) + 1:].split('-')
        if len(parts) >= 2 and parts[1] == hname(h) and (folder / 'record.json').is_file():
            if accepted(jread(folder / 'record.json')):
                found.append(folder)
    assert found, ('no accepted block ends at this hour', label, h)
    cp = jread(found[-1] / 'checkpoint.json')
    assert cp['time_s'] == T0 + h * HOUR and cp['fingerprint'] == built['fingerprint']
    return cp


def probe(prefix, cp, loss):
    """Rheobase search from one history state: pre 300 s and bisection, separately with the channel working and with
    the KCNQ current off (same build).  The loss rule stays on in a loss branch."""
    t1 = cp['time_s']
    arms = {}
    for arm in ARMS:
        work, record = stage('%s-pre%d-%s' % (prefix, PRE_S, arm), cp, t1, t1 + PRE_S, 1., 1., block=(arm == 'block'), loss=loss,
                             note='rest before the step; arm ' + arm)
        if record['status'] != 'completed':
            print('STOP: pre stage failed', prefix, arm, flush=True)
            return
        arms[arm] = dict(checkpoint=jread(work / 'checkpoint.json'), record=record, folder=work.name)
        print('PRE', prefix, arm, 'accepted', accepted(record), 'crossings', record['native_soma_crossings_s'],
              'V soma first/last/max', record.get('soma_voltage_first_last_max_mV'), flush=True)
    t2 = t1 + PRE_S
    results = {}

    def fires(arm, current):
        name = '%s-probe-%s-%s' % (prefix, arm, pa_tag(current))
        work, record = stage(name, arms[arm]['checkpoint'], t2, t2 + STEP_S, .005, .0025, current_pA=current,
                             block=(arm == 'block'), stop_on_spike=True, loss=loss, note='0.5 s soma step; arm ' + arm)
        fired = len(record['soma_crossings_s']) > 0 or len(record.get('native_soma_crossings_s', [])) > 0
        results[arm]['probes'].append(dict(current_pA=current, fired=fired, folder=work.name, status=record['status'],
                                           first_crossing_after_onset_s=(min(record['soma_crossings_s'] + record.get('native_soma_crossings_s', [])) - t2) if fired else None,
                                           soma_voltage_max_mV=record.get('soma_voltage_first_last_max_mV', [None] * 3)[2],
                                           wall_seconds=record['wall_seconds'],
                                           native_checks_above_5e_5=record.get('native_checks_above_5e_5')))
        print('PROBE', prefix, arm, current, 'fired' if fired else 'silent', flush=True)
        return fired

    def bisect(arm, lo, hi):
        while hi - lo > TOL_PA:
            mid = round((lo + hi) / 2, 6)
            if fires(arm, mid):
                hi = mid
            else:
                lo = mid
        return lo, hi

    def bracket(arm, lo, hi):
        """lo silent, hi firing; both verified by a probe unless lo is 0 (the pre stage is the 0 pA record)."""
        spontaneous = len(arms[arm]['record']['native_soma_crossings_s']) > 0
        if spontaneous:
            return None, 0.
        if fires(arm, lo):
            hi, step = lo, max(2 * TOL_PA, hi - lo)
            while True:
                lo = round(hi - step, 6)
                if lo <= 0.:
                    lo = 0.
                    break
                if not fires(arm, lo):
                    break
                hi, step = lo, step * 2
        else:
            if not fires(arm, hi):
                step = max(hi - lo, 2 * TOL_PA)
                while True:
                    lo, hi = hi, round(hi + step, 6)
                    if hi > MAX_PA:
                        return lo, None
                    if fires(arm, hi):
                        break
                    step *= 2
        return lo, hi

    lo, hi = START_BRACKET
    for arm in ARMS:
        results[arm] = dict(probes=[], pre_folder=arms[arm]['folder'])
        b = bracket(arm, lo, hi)
        if b[0] is None:
            results[arm].update(spontaneous_firing_at_rest=True, bracket_pA=None)
            continue
        if b[1] is None:
            results[arm].update(no_spike_up_to_pA=b[0], bracket_pA=None)
            continue
        b = bisect(arm, *b)
        results[arm].update(bracket_pA=list(b), rheobase_mid_pA=(b[0] + b[1]) / 2, half_width_pA=(b[1] - b[0]) / 2)
        print('RHEOBASE', prefix, arm, b, flush=True)
        try:
            work, record = stage('%s-confirm-%s-%s' % (prefix, arm, pa_tag(b[1])), arms[arm]['checkpoint'], t2, t2 + STEP_S, .005, .0025,
                                 current_pA=b[1], block=(arm == 'block'), loss=loss, note='complete 0.5 s run at the firing bound; arm ' + arm)
            results[arm]['confirmation'] = dict(current_pA=b[1], folder=work.name, status=record['status'],
                spikes=len(record.get('native_soma_crossings_s', [])),
                crossings_after_onset_s=[v - t2 for v in record.get('native_soma_crossings_s', [])],
                native_checks_max_abs=record.get('native_checks_max_abs'),
                native_checks_above_5e_5=record.get('native_checks_above_5e_5'),
                branched_balance_validation=record.get('branched_balance_validation'))
        except Exception:
            results[arm]['confirmation'] = dict(current_pA=b[1], failed=traceback.format_exc())
            print('CONFIRM FAILED', prefix, arm, flush=True)
            traceback.print_exc(file=LOG_FILE)
        if arm == 'control':
            lo, hi = b               # the block search starts from the control bracket
    out = dict(author='claude', msk=clock(), prefix=prefix, state_time_s=t1, hours_after_2528h=(t1 - T0) / HOUR, tdp_loss=bool(loss),
               state={n: cp['state'][col(n)] for n in WATCH},
               g_total_nS=G, gate=GATE, replace_slow_fraction=NATIVE_F, step_s=STEP_S, tolerance_pA=TOL_PA,
               pre_s=PRE_S, fingerprint=built['fingerprint'], results=results, environment=ENV)
    a, b = results['control'].get('rheobase_mid_pA'), results['block'].get('rheobase_mid_pA')
    if a is not None and b is not None:
        out.update(shift_block_minus_control_pA=b - a, shift_percent_of_control=100 * (b - a) / a,
                   shift_uncertainty_pA=results['control']['half_width_pA'] + results['block']['half_width_pA'])
    rm.save(GDIR / ('search_%s_%s.json' % (prefix, stamp())), out)
    print('SEARCH DONE', prefix, json.dumps({k: out.get(k) for k in ('shift_block_minus_control_pA', 'shift_percent_of_control')}),
          'rheobase', a, b, flush=True)


def check():
    """Right-hand side at the start state (loss rule off and on), then 60 s with the rule on."""
    v, p, k = col(SOMA_V), col(PROCESS_V), col(TARDBP)
    LOSS['scale'] = LOSS_SCALE        # the build check uses the rule of Experiment 02
    work, record = run_stage(fresh_name('check'), cp_g, T0, T0 + 1., .5, .5, dry=True, note='build check, no integration')
    with np.load(work / 'initial_rhs.npz', allow_pickle=False) as f:
        rhs, state = f['rhs'].copy(), f['state'].copy()
    assert np.array_equal(state, SAVED_RHS['state'])
    d = rhs - SAVED_RHS['rhs']
    order = np.argsort(-abs(d))[:40]
    rm.save(work / 'rhs_comparison.json', dict(author='claude', msk=clock(), g_total_nS=G,
            saved='right-hand side of the release build at the start state (rest point 2528 h)', bitwise_equal=bool(np.array_equal(rhs, SAVED_RHS['rhs'])),
            changed_components=int(np.count_nonzero(d)), max_abs_difference=float(np.max(abs(d))),
            largest=[dict(index=int(i), column=COLUMNS[i], saved=float(SAVED_RHS['rhs'][i]), new=float(rhs[i]), difference=float(d[i])) for i in order],
            voltage_rates_mV_s=dict(soma=[float(SAVED_RHS['rhs'][v]), float(rhs[v])], process=[float(SAVED_RHS['rhs'][p]), float(rhs[p])])))
    print('CHECK rhs bitwise equal', bool(np.array_equal(rhs, SAVED_RHS['rhs'])), 'changed', int(np.count_nonzero(d)),
          'max', float(np.max(abs(d))), 'dV/dt soma', float(rhs[v]), 'process', float(rhs[p]), flush=True)
    work2, record2 = run_stage(fresh_name('check-loss'), cp_g, T0, T0 + 1., .5, .5, dry=True, loss=True,
                               note='build check with the TDP-43 loss rule, no integration')
    with np.load(work2 / 'initial_rhs.npz', allow_pickle=False) as f:
        rhs2, state2 = f['rhs'].copy(), f['state'].copy()
    assert np.array_equal(state2, state)
    changed = [COLUMNS[i] for i in np.flatnonzero(rhs2 != rhs)]
    gross = float(rhs[k] + max(state[k], 0.) / NUC_TAU_S)
    expected = float(rhs[k] - LOSS_SCALE * gross)
    rm.save(work2 / 'loss_rule_check.json', dict(author='claude', msk=clock(), changed_columns=changed,
            state=float(state[k]), rhs_without=float(rhs[k]), rhs_with=float(rhs2[k]), gross_transcription=gross,
            expected_rhs_with=expected, difference_to_expected=float(rhs2[k] - expected), tdp_loss_calls=record2['tdp_loss_calls']))
    print('CHECK loss rule: changed columns', changed, 'rhs', float(rhs[k]), '->', float(rhs2[k]), 'expected', expected,
          'gross', gross, flush=True)
    assert changed == [TARDBP] and abs(rhs2[k] - expected) <= 1e-15 * max(1., abs(gross))
    work3, record3 = run_stage(fresh_name('check-loss60'), cp_g, T0, T0 + 60., 5., 5., loss=True,
                               note='60 s with the TDP-43 loss rule: native checks of a loss block')
    print('CHECK loss 60 s: status', record3['status'], 'accepted', accepted(record3) if record3['status'] == 'completed' else None,
          'checks above 5e-5', record3.get('native_checks_above_5e_5'), 'max', record3.get('native_checks_max_abs'),
          'branched', record3.get('branched_balance_validation'), flush=True)


def main():
    for command in COMMANDS:
        print('COMMAND', ':'.join(command), clock(), flush=True)
        if command[0] == 'check':
            assert len(command) == 1
            check()
        elif command[0] == 'control':
            assert len(command) == 2
            if history('ctl', cp_g, 0., float(command[1]), False) is None:
                return
        elif command[0] == 'loss':
            assert len(command) in (3, 4)
            h0, h1 = float(command[1]), float(command[2])
            scale = float(command[3]) if len(command) == 4 else LOSS_SCALE
            assert 0. < scale < 1.
            LOSS['scale'] = scale
            label = loss_label(scale, h0)
            print('LOSS scale', scale, 'label', label, flush=True)
            if history(label, checkpoint_at('ctl', h0, cp_g), h0, h1, True) is None:
                return
        elif command[0] == 'return':
            # the half-production branch (left the control at h0) continues from hour hr with the rule off
            assert len(command) == 4
            h0, hr, h1 = float(command[1]), float(command[2]), float(command[3])
            assert h0 < hr < h1
            label = 'return%s%s' % (hname(h0), hname(hr))
            parent = checkpoint_at(loss_label(LOSS_SCALE, h0), hr, cp_g)
            show(loss_label(LOSS_SCALE, h0), hr, parent)
            if history(label, parent, hr, h1, False) is None:
                return
        elif command[0] == 'leak':
            assert len(command) == 4
            h0, h1, factor = float(command[1]), float(command[2]), float(command[3])
            assert factor > 1. and h0 < h1
            LEAK['factor'] = factor
            label = leak_label(factor, h0)
            print('LEAK factor', factor, 'label', label, 'passive TDP-43 permeability', NCT_V17, '->', NCT_V17 * factor, flush=True)
            if history(label, checkpoint_at('ctl', h0, cp_g), h0, h1, False, leak=True) is None:
                return
        elif command[0] == 'leakrule':
            assert len(command) == 2
            factor = float(command[1])
            assert factor >= 1.
            text = ('%g' % factor).replace('.', 'p')
            work, record = run_stage(fresh_name('leakrule-off-' + text), cp_g, T0, T0 + 1., .5, .5, dry=True,
                                     note='right-hand side with the leak off, no integration')
            with np.load(work / 'initial_rhs.npz', allow_pickle=False) as f:
                rhs, state = f['rhs'].copy(), f['state'].copy()
            assert np.array_equal(state, SAVED_RHS['state'])
            LEAK['factor'] = factor
            work2, record2 = run_stage(fresh_name('leakrule-on-' + text), cp_g, T0, T0 + 1., .5, .5, dry=True, leak=True,
                                       note='right-hand side with the leak on, factor %g, no integration' % factor)
            with np.load(work2 / 'initial_rhs.npz', allow_pickle=False) as f:
                rhs2, state2 = f['rhs'].copy(), f['state'].copy()
            assert np.array_equal(state2, state)
            changed = [int(i) for i in np.flatnonzero(rhs2 != rhs)]
            i_c, i_n = col(NCT_NAMES[0]), col(NCT_NAMES[1])
            i_in, i_out, i_f = col(NCT_NAMES[29]), col(NCT_NAMES[30]), col(NUCLEAR_FRACTION)
            net = float(rhs[i_in] - rhs[i_out])          # passive TDP-43 flux into the nucleus at the start state
            expected = (factor - 1.) * net
            out = dict(author='claude', msk=clock(), factor=factor, native_passive_TDP_permeability_s_inv=NCT_V17,
                       allowed_columns=[COLUMNS[i] for i in LEAK_COLUMNS], changed_components=changed,
                       changed_columns=[COLUMNS[i] for i in changed], bitwise_equal=bool(np.array_equal(rhs2, rhs)),
                       passive_in=[float(rhs[i_in]), float(rhs2[i_in])], passive_out=[float(rhs[i_out]), float(rhs2[i_out])],
                       net_passive_inward=net, expected_nuclear_shift=expected,
                       cytoplasmic_shift=float(rhs2[i_c] - rhs[i_c]), nuclear_shift=float(rhs2[i_n] - rhs[i_n]),
                       rhs_nuclear_fraction=[float(rhs[i_f]), float(rhs2[i_f])], leak_calls=record2['tdp_leak_calls'])
            rm.save(work2 / 'leak_rule_check.json', out)
            print('LEAKRULE factor', factor, 'changed', out['changed_columns'], 'bitwise equal', out['bitwise_equal'],
                  'passive in', out['passive_in'], 'out', out['passive_out'], 'nuclear shift', out['nuclear_shift'],
                  'expected', expected, 'cytoplasmic shift', out['cytoplasmic_shift'], 'nuclear fraction rate',
                  out['rhs_nuclear_fraction'], flush=True)
            assert set(changed) <= set(LEAK_COLUMNS) and bool(changed) == (factor > 1.)
            if factor > 1.:
                for i in (i_in, i_out):
                    assert abs(rhs2[i] - factor * rhs[i]) <= 1e-15 * factor * abs(rhs[i]), (i, rhs[i], rhs2[i])
                assert abs(out['nuclear_shift'] - expected) <= 1e-6 * abs(expected), (out['nuclear_shift'], expected)
                assert abs(out['cytoplasmic_shift'] + expected) <= 1e-6 * abs(expected), (out['cytoplasmic_shift'], expected)
        elif command[0] == 'rule':
            assert len(command) == 2
            scale = float(command[1])
            assert 0. <= scale < 1.
            k = col(TARDBP)
            text = ('%g' % scale).replace('.', 'p')
            work, record = run_stage(fresh_name('rule-off-' + text), cp_g, T0, T0 + 1., .5, .5, dry=True,
                                     note='right-hand side with the loss rule off, no integration')
            with np.load(work / 'initial_rhs.npz', allow_pickle=False) as f:
                rhs, state = f['rhs'].copy(), f['state'].copy()
            assert np.array_equal(state, SAVED_RHS['state'])
            LOSS['scale'] = scale
            work2, record2 = run_stage(fresh_name('rule-on-' + text), cp_g, T0, T0 + 1., .5, .5, dry=True, loss=True,
                                       note='right-hand side with the loss rule on, scale %g, no integration' % scale)
            with np.load(work2 / 'initial_rhs.npz', allow_pickle=False) as f:
                rhs2, state2 = f['rhs'].copy(), f['state'].copy()
            assert np.array_equal(state2, state)
            changed = [COLUMNS[i] for i in np.flatnonzero(rhs2 != rhs)]
            gross = float(rhs[k] + max(state[k], 0.) / NUC_TAU_S)
            expected = float(rhs[k] - scale * gross)
            rm.save(work2 / 'loss_rule_check.json', dict(author='claude', msk=clock(), scale=scale, changed_columns=changed,
                    bitwise_equal=bool(np.array_equal(rhs2, rhs)), state=float(state[k]), rhs_without=float(rhs[k]),
                    rhs_with=float(rhs2[k]), gross_transcription=gross, expected_rhs_with=expected,
                    difference_to_expected=float(rhs2[k] - expected), tdp_loss_calls=record2['tdp_loss_calls']))
            print('RULE scale', scale, 'changed columns', changed, 'bitwise equal', bool(np.array_equal(rhs2, rhs)),
                  'rhs', float(rhs[k]), '->', float(rhs2[k]), 'expected', expected, flush=True)
            assert changed == ([TARDBP] if scale > 0. else []) and abs(rhs2[k] - expected) <= 1e-15 * max(1., abs(gross))
        elif command[0] == 'probe':
            if command[1] == 'ctl':
                assert len(command) == 3
                h = float(command[2])
                cp = checkpoint_at('ctl', h, cp_g)
                show('ctl', h, cp)
                probe('ctl-%s' % hname(h), cp, False)
            else:
                assert command[1] == 'loss' and len(command) == 4
                h0, h = float(command[2]), float(command[3])
                label = 'loss%s' % hname(h0)
                cp = checkpoint_at(label, h, cp_g)
                show(label, h, cp)
                probe('%s-%s' % (label, hname(h)), cp, True)


try:
    main()
    print('END', clock(), flush=True)
except BaseException:
    print('FAILED', clock(), flush=True)
    traceback.print_exc(file=LOG_FILE)
    raise
