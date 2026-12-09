"""[claude] 2026-11-28. N11.1.3: versioned adapter ("branch") of the endolysosomal module v3 for the common model.

Answers remarks E1, E2, E8 and E10 of research/2026-11-28-endolysosome-N1113-review-for-claude.md.
It is an interface for Codex to connect; it is NOT connected. It imports nothing from the host, replaces no host
function (no load_module / state_schema substitution) and writes nothing into host states.

Contract in one paragraph (details: contract(), and the reply file in research/):
  * The host calls early_factors(tail) BEFORE it evaluates aggregate clearance and everything that depends on it
    (labels, ledgers, UPS / non-UPS split, ATP). In mode "aggregate_early" the answer is
        {"aggregate_lysosome_availability": R},  R >= 0, dimensionless, 1 at the reference of the module,
    WITHOUT the schedule's fusion support. The host forms  E_new = fusion_schedule * E_conn * R  and uses it in place
    of "encounter" in the lysosomal share of AGGREGATE clearance only. f_a, the clearance coefficients, the feedback
    switch and E_conn belong to the live host configuration; this adapter keeps no copy of the host law.
  * The same fusion_schedule is passed to tail_rhs() as the control "fusion", so the schedule is counted exactly once
    in the host term and once in the module's own vacuole-lysosome fusion.
  * In modes "off" and "observer" early_factors() is empty and the host right-hand side must be the previous one.
  * late_corrections() is always empty: nothing is added to host derivatives after the budgets are computed.
  * A first connection (tail = reference) and a continuation (tail restored from a checkpoint) are different calls;
    a continuation never rebuilds the reference. An incompatible configuration, schema or tail is rejected.
"""
from dataclasses import asdict
import hashlib
import json
import math
from pathlib import Path

import numpy as np

import endolysosome_v3 as EL

VERSION = 'endolysosome_branch/3.0.0'
HERE = Path(__file__).resolve().parent
MODES = ('off', 'observer', 'aggregate_early')
EARLY_FACTOR = 'aggregate_lysosome_availability'
# Host states read by NAME (indices of the archived CAR15 schema are kept only as a cross-check for the report).
HOST_NAMES = dict(
    a=('lysosome_degradation_capacity',), pos=('axonal_lysosome_position_capacity',),
    aggregates=('aggregate_fast_U', 'aggregate_fast_P', 'aggregate_fast_large_N', 'aggregate_fast_small_N',
                'aggregate_slow_U', 'aggregate_slow_P', 'aggregate_slow_large_N', 'aggregate_slow_small_N'),
    m=('mTORC1_nutrient_activity_proxy',), cal=('native_open', 'processed_open', 'fragile_open'),
    tdp=('TDP_U', 'TDP_P'), golgi=('KCNQ_WT_Golgi', 'KCNQ_delta_Golgi'))
ARCHIVED_CAR15_INDEX = dict(a=(72,), pos=(68,), aggregates=tuple(range(37, 45)), m=(536,), cal=(28, 29, 32), tdp=(6, 7),
                            golgi=(345, 351))
SIGNAL_MEANING = dict(
    a='lysosome degradation capacity of the host (proteolytic capacity, not a number of pumps)',
    pos='axonal lysosome position capacity of the host',
    aggregates='sum of the eight TDP-43 aggregate pools; the excess over the connection state drives formation',
    m='mTORC1 proxy of the host',
    cal='open calpain: native + processed + fragile',
    tdp='SOLUBLE full-length TDP-43 (TDP_U + TDP_P). It is NOT a measurement of nuclear TDP-43 function; g_TDP > 0 '
        'needs an explicit owner of the signal (tdp_signal_owner)',
    golgi='KCNQ2 in the Golgi, WT + delta. It is NOT a flux of functional channels to the surface; the KCNQ2 pool of '
          'the module stays a separate relative pool')
TDP_OWNERS = (None, 'host_soluble_TDP_U_plus_TDP_P', 'external')
H_OWNERS = (None, 'external')
NEGATIVE_TOLERANCE = 1e-9          # relative to the scale of a state: larger negative values are reported, not hidden
# [E10] Who owns mass, labels, ATP and amino acids of every cargo this branch touches (one entry per cargo, all four).
OWNERS = dict(
    TDP43_aggregates=dict(
        mass='host states aggregate_* (the module holds none)', labels='host labelled_aggregate_*',
        ATP='host proteostasis budget (ledgers soma_clearance_ATP_uM, soma_TDP_nonUPS_ATP_uM)',
        amino_acids='host; aggregate clearance returns none today, and this branch adds none',
        ledgers='host TDP_removed, aggregate_clearance_cumulative, soma_TDP_UPS/nonUPS_cleared_lineage',
        module_role='dimensionless early factor only; no TDP-43 mass passes through the vacuoles of the module',
        competition='none: aggregate clearance does not occupy lysosomes of the module'),
    TDP43_soluble=dict(
        mass='host', labels='host', ATP='host', amino_acids='host recycling of soluble TDP-43',
        module_role='not connected: host law with its own lysosomal fraction', competition='none'),
    ferritin_NCOA4=dict(
        mass='host iron owner', labels='host ferritin labels and NCOA4 pools', ATP='host', amino_acids='host',
        module_role='not connected; the v2 mode agg_fe is withdrawn until labels and NCOA4 are part of a contract',
        competition='none'),
    KCNQ2=dict(
        mass='host channel owner (ER, Golgi, surface, process); the module pool is a separate relative amount',
        labels='none in the module', ATP='not charged by the module', amino_acids='not returned by the module',
        module_role='reads KCNQ2 in the Golgi, returns nothing; K_surface of the module is not the host surface pool',
        competition='none: delivery to a lysosome needs a free lysosome but does not use it up'),
    autophagic_vacuoles=dict(
        mass='none: counts per cell', labels='none', ATP='formation and transport are not charged',
        amino_acids='digestion returns none: counts are not converted into amino acids',
        module_role='counts of vacuoles; the only load they put on a shared resource is one lysosome per fusion',
        competition='vacuoles compete with each other for free lysosomes'),
    TMEM106B=dict(
        mass='none in the host: relative chain count T, Q, F in the module', labels='none', ATP='not charged',
        amino_acids='not returned', module_role='modulates fusion, transport, turnover and occupancy of lysosomes',
        competition='fibrils occupy free lysosomes (g_F)'))
# Shared resource, not a cargo.
RESOURCES = dict(
    lysosome_populations=dict(
        owner_proposed='this module: free, fibril-occupied, in autolysosomes, in transit, damaged (counts)',
        N11_1_1='per-organelle acidification energetics, pumps, area and volume; it should receive an explicitly '
                'defined count from one owner (not decided: free vs all acidified compartments)',
        not_feedback='m_V and m_size are outputs only and are not verified as a feedback'))


def _sha(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, ensure_ascii=True, separators=(',', ':'), default=float)
                          .encode()).hexdigest()


def code_hashes():
    return {n: hashlib.sha256((HERE / n).read_bytes()).hexdigest()
            for n in ('endolysosome_v3.py', 'branch_v3.py')}


def schema():
    names = list(EL.STATE)
    return dict(module_version=EL.VERSION, names=names, units=[EL.UNITS[n] for n in names], count=len(names),
                physical=EL.NP, ledgers=EL.NF, sha256=_sha(names))


def resolve_host(columns):
    """Indices of the host states by NAME. A missing or repeated name is an error (positions alone are not trusted)."""
    cols = list(columns)
    where = {}
    for i, n in enumerate(cols):
        where.setdefault(n, []).append(i)
    out, moved = {}, {}
    for key, names in HOST_NAMES.items():
        idx = []
        for n in names:
            hits = where.get(n, [])
            if len(hits) != 1:
                raise ValueError(f'host state "{n}" for signal "{key}": found {len(hits)} times in the schema')
            idx.append(hits[0])
        out[key] = idx
        if tuple(idx) != ARCHIVED_CAR15_INDEX[key]:
            moved[key] = dict(now=idx, archived_CAR15=list(ARCHIVED_CAR15_INDEX[key]))
    return out, moved


class EndolysosomeBranch:
    """One optional branch of the common model. Create with first_connection() or restart(), not directly."""

    def __init__(self, config):
        self.config = config
        self.mode = config['mode']
        self.module = EL.Endolysosome(EL.EndolysosomeParameters(**config['parameters']))
        self.idx = {k: list(v) for k, v in config['host_signal_indices'].items()}
        self.conn = dict(config['connection_signals'])
        self.static = dict(config['static_controls'])
        g = self.module.p.g_agg
        self._form0 = 1. + g * self.conn['e'] / (1. + self.conn['e'])

    # ---------- construction ----------
    @staticmethod
    def _check_settings(params, mode, static_controls, tdp_signal_owner, h_owner):
        if mode not in MODES:
            raise ValueError('mode must be one of ' + ', '.join(MODES))
        params.validate()
        bad = set(static_controls) - set(EL.CONTROLS)
        if bad:
            raise ValueError('static controls may set only controls, not host signals: ' + ', '.join(sorted(bad)))
        if 'fusion' in static_controls:
            raise ValueError('"fusion" comes from the schedule (it is shared with the host term); it cannot be static')
        for k, v in static_controls.items():
            if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) or v < 0:
                raise ValueError(f'static control {k}: finite non-negative number required')
        if tdp_signal_owner not in TDP_OWNERS or h_owner not in H_OWNERS:
            raise ValueError('unknown signal owner')
        if params.g_TDP > 0 and tdp_signal_owner is None:
            raise ValueError('g_TDP > 0 needs tdp_signal_owner: soluble TDP-43 of the host is not nuclear function')

    @classmethod
    def first_connection(cls, columns, host_state, parameters=None, mode='observer', static_controls=None,
                         tdp_signal_owner=None, h_owner=None, origin=None, aggregate_baseline=None):
        """New switch-on: connection signals are read from the host state, the tail starts at the reference.

        aggregate_baseline: the host's own baseline of the aggregate sum (its base_aggregate), if the host wants the
        aggregate excess counted from it as in its generic queue; default: the sum at the connection state.
        """
        params = parameters or EL.EndolysosomeParameters()
        static_controls = dict(static_controls or {})
        cls._check_settings(params, mode, static_controls, tdp_signal_owner, h_owner)
        idx, moved = resolve_host(columns)
        z = np.asarray(host_state, float)
        if len(z) != len(list(columns)):
            raise ValueError('host state and schema have different lengths')
        raw = cls._raw(z, idx)
        base_agg = raw['aggregates'] if aggregate_baseline is None else float(aggregate_baseline)
        if not math.isfinite(base_agg) or base_agg < 0:
            raise ValueError('aggregate_baseline must be finite and non-negative')
        conn = dict(a=raw['a'], pos=raw['pos'], e=max(raw['aggregates'] - base_agg, 0.), aggregates=base_agg,
                    m=raw['m'], cal=raw['cal'], tdp=raw['tdp'], golgi=raw['golgi'])
        for k in ('a', 'pos', 'm', 'cal', 'tdp', 'golgi'):
            if not conn[k] > 0:
                raise ValueError(f'connection signal {k} must be positive (it is a normalisation), got {conn[k]}')
        if conn['aggregates'] < 0:
            raise ValueError('connection aggregate sum is negative')
        config = dict(
            branch_version=VERSION, module_version=EL.VERSION, mode=mode, parameters=params.numeric(),
            parameters_sha256=_sha(params.numeric()), provenance=params.provenance, regime=params.regime(),
            static_controls=static_controls, tdp_signal_owner=tdp_signal_owner, h_owner=h_owner,
            host_signal_names={k: list(v) for k, v in HOST_NAMES.items()}, host_signal_indices=idx,
            host_indices_differ_from_archived_CAR15=moved, signal_meaning=SIGNAL_MEANING,
            connection_signals=conn, schema=schema(), code_sha256=code_hashes(), owners=OWNERS,
            resources=RESOURCES,
            early_factors=[EARLY_FACTOR] if mode == 'aggregate_early' else [], writes_to_host=[],
            connection=dict(kind='first_connection', host_state_sha256=_sha([float(x) for x in z]),
                            origin=origin or 'not stated'),
            limits='process 100 um (model geometry); rodent and cell-line numbers; no human calibration; no cargo '
                   'competition for KCNQ2 or TDP-43; vacuoles carry no mass, ATP or amino acids')
        branch = cls(config)
        return branch, branch.module.y_ref.copy()

    @classmethod
    def restart(cls, config, tail, columns=None):
        """Continuation of an already connected branch: the configuration and the tail are checked, never rebuilt."""
        cfg = json.loads(json.dumps(config))                      # detach from the caller's object
        if cfg.get('branch_version') != VERSION or cfg.get('module_version') != EL.VERSION:
            raise ValueError('configuration of another branch or module version: use an explicit migration')
        params = EL.EndolysosomeParameters(**cfg['parameters'])
        if _sha(params.numeric()) != cfg.get('parameters_sha256'):
            raise ValueError('parameters do not match their recorded hash')
        if cfg.get('schema') != schema():
            raise ValueError('state schema differs from this code: restart refused')
        if cfg.get('code_sha256') != code_hashes():
            raise ValueError('module or adapter code changed since the checkpoint: restart refused')
        cls._check_settings(params, cfg['mode'], cfg['static_controls'], cfg['tdp_signal_owner'], cfg['h_owner'])
        if columns is not None:
            idx, _ = resolve_host(columns)
            if idx != {k: list(v) for k, v in cfg['host_signal_indices'].items()}:
                raise ValueError('host schema moved the signals this branch reads: restart refused')
        branch = cls(cfg)
        return branch, branch.validate_tail(tail)

    # ---------- states ----------
    def validate_tail(self, tail):
        y = np.asarray(tail, float)
        if y.shape != (len(EL.STATE),):
            raise ValueError(f'tail has {y.shape} values, the schema needs {len(EL.STATE)}')
        if not np.isfinite(y).all():
            raise FloatingPointError('non-finite tail')
        scale = np.maximum(abs(self.module.y_ref), 1.)
        worst = float((y / scale).min())
        if worst < -NEGATIVE_TOLERANCE:
            name = EL.STATE[int(np.argmin(y / scale))]
            raise ArithmeticError(f'substantially negative state {name} ({worst:.3g} of its scale)')
        return y.copy()

    @staticmethod
    def _raw(z, idx):
        vals = {k: float(sum(z[i] for i in ii)) for k, ii in idx.items()}
        if not all(math.isfinite(v) for v in vals.values()):
            raise FloatingPointError('non-finite host signal: ' + ', '.join(k for k, v in vals.items() if not math.isfinite(v)))
        return vals

    def host_signals(self, z):
        """Raw host signals / connection values, projected to >= 0 as the host law does (max(y, 0)). NaN raises."""
        raw = self._raw(np.asarray(z, float), self.idx)
        c = self.conn
        pos = lambda x: x if x > 0. else 0.                      # noqa: E731
        e = pos(raw['aggregates'] - c['aggregates'])
        g = self.module.p.g_agg
        return dict(a=pos(raw['a']) / c['a'], pos=pos(raw['pos']) / c['pos'], m_rel=pos(raw['m']) / c['m'],
                    cal_rel=pos(raw['cal']) / c['cal'], tdp_host_rel=pos(raw['tdp']) / c['tdp'],
                    golgi_rel=pos(raw['golgi']) / c['golgi'], form_rel=(1. + g * e / (1. + e)) / self._form0)

    def negative_excursion(self, z_trajectory):
        """Largest negative host signal along a trajectory, relative to its connection value (0 if none)."""
        z = np.atleast_2d(np.asarray(z_trajectory, float))
        worst = 0.
        for k in ('a', 'pos', 'm', 'cal', 'tdp', 'golgi'):
            v = z[:, self.idx[k]].sum(1) / self.conn[k]
            worst = max(worst, float(-v.min()))
        return max(worst, 0.)

    def inputs(self, z, schedule_controls=None, named_inputs=None):
        """Inputs of the module for one right-hand-side call."""
        sc, ni = dict(schedule_controls or {}), dict(named_inputs or {})
        bad = set(sc) - set(EL.CONTROLS)
        if bad:
            raise ValueError('unknown schedule control: ' + ', '.join(sorted(bad)))
        both = set(sc) & set(self.static)
        if both:
            raise ValueError('control set both statically and by the schedule: ' + ', '.join(sorted(both)))
        s = self.host_signals(z)
        kw = dict(a=s['a'], pos=s['pos'], m_rel=s['m_rel'], cal_rel=s['cal_rel'], golgi_rel=s['golgi_rel'],
                  form_rel=s['form_rel'], e_agg=0.)
        owner = self.config['tdp_signal_owner']
        if owner == 'host_soluble_TDP_U_plus_TDP_P':
            kw['tdp_rel'] = s['tdp_host_rel']
        elif owner == 'external':
            if 'tdp_rel' not in ni:
                raise ValueError('tdp_rel must be supplied by its owner (named input)')
            kw['tdp_rel'] = ni.pop('tdp_rel')
        if self.config['h_owner'] == 'external':
            if 'h' not in ni:
                raise ValueError('h must be supplied by the acidity owner (named input)')
            kw['h'] = ni.pop('h')
        if ni:
            raise ValueError('named inputs without a declared owner: ' + ', '.join(sorted(ni)))
        kw.update(self.static)
        kw.update(sc)
        return EL.Inputs(**kw)                                     # validates finiteness and sign of every field

    # ---------- the three calls of one right-hand side ----------
    def early_factors(self, tail):
        """Called BEFORE the host evaluates aggregate clearance. Empty unless mode is "aggregate_early"."""
        if self.mode != 'aggregate_early':
            return {}
        return {EARLY_FACTOR: self.module.aggregate_availability(tail)}

    def tail_rhs(self, z, tail, schedule_controls=None, named_inputs=None):
        """Derivative of the module states. In mode "off" the branch has no states and must not be called."""
        if self.mode == 'off':
            raise RuntimeError('branch is off: it owns no states')
        return self.module.rhs(0., tail, self.inputs(z, schedule_controls, named_inputs))

    @staticmethod
    def late_corrections():
        """Corrections to host derivatives after the budgets: none, in every mode (remark E1)."""
        return {}

    # ---------- checks and observers ----------
    def checks(self, tail_trajectory, base_tail, z_trajectory=None):
        b = EL.flux_balance(tail_trajectory, base_tail)
        scale = np.maximum(abs(self.module.y_ref[:EL.NP]), 1.)
        y = np.atleast_2d(np.asarray(tail_trajectory, float))
        out = {'endolysosome_flux_balance_' + n: v for n, v in b['per_state_rel'].items()}
        out['endolysosome_ledger_ran_backwards'] = max(0., -b['min_ledger_increment'])
        out['endolysosome_negative_state'] = max(0., float(-(y[:, :EL.NP] / scale).min()))
        if z_trajectory is not None:
            out['endolysosome_negative_host_signal'] = self.negative_excursion(z_trajectory)
        return out

    def observe(self, z, tail, schedule_controls=None, named_inputs=None):
        u = self.inputs(z, schedule_controls, named_inputs)
        out = self.module.observe(tail, u)
        out['fusion_schedule'] = u.fusion
        return out

    # ---------- cache ----------
    def cache_key(self, checkpoint_sha256, schedule_sha256, solver):
        """Key of one run: code, schema, parameters, mode, controls, connection, input checkpoint, schedule, solver."""
        c = self.config
        return _sha(dict(code=c['code_sha256'], schema=c['schema']['sha256'], parameters=c['parameters_sha256'],
                         mode=c['mode'], static_controls=c['static_controls'], connection=c['connection_signals'],
                         owners=[c['tdp_signal_owner'], c['h_owner']], checkpoint=checkpoint_sha256,
                         schedule=schedule_sha256, solver=solver))


def cache_valid(done_record, key, root):
    """A finished run may be reused only if its key matches and every listed output exists with its recorded hash."""
    if not isinstance(done_record, dict) or done_record.get('cache_key') != key or done_record.get('complete') is not True:
        return False
    outputs = done_record.get('outputs')
    if not isinstance(outputs, dict) or not outputs:
        return False
    for rel, digest in outputs.items():
        p = Path(root) / rel
        if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest() != digest:
            return False
    return True


# ---------- explicit migration of an archived v2 tail (36 states) ----------
V2_STATE = ('AP_tip', 'AM_tip', 'AP_proc', 'AM_proc', 'AMa_proc', 'Xn', 'Xa', 'AV_soma', 'AL_soma',
            'Lys_soma', 'Lys_proc', 'Lys_damaged', 'T', 'Q', 'F', 'K_surface', 'K_endosome', 'K_late',
            'L_formed_tip', 'L_formed_proc', 'L_formed_soma', 'L_AL_degraded',
            'L_lys_biogenesis', 'L_lys_turnover', 'L_lys_lysophagy', 'L_lys_damaged',
            'L_K_delivered', 'L_K_endocytosed', 'L_K_calpain', 'L_K_recycled', 'L_K_degraded',
            'L_T_synth', 'L_T_degraded', 'L_T_shed', 'L_Q_degraded', 'L_F_formed')
V2_LEDGER_MAP = dict(
    L_formed_tip=('L_form_tip',), L_formed_proc=('L_form_proc',), L_formed_soma=('L_form_soma',),
    L_AL_degraded=('L_digest_AL',), L_lys_biogenesis=('L_lys_biogenesis',),
    L_lys_turnover=('L_lys_turn_soma',),              # v2 summed soma and process; the split is not recoverable
    L_lys_lysophagy=('L_lys_lysophagy',), L_lys_damaged=('L_lys_damage',),
    L_K_delivered=('L_K_delivery',), L_K_endocytosed=('L_K_endocytosis',), L_K_calpain=('L_K_calpain',),
    L_K_recycled=('L_K_recycle',),
    L_K_degraded=('L_K_to_lysosome', 'L_K_hydrolysis'),   # in v2 leaving the late endosome WAS degradation
    L_T_synth=('L_T_synth',), L_T_degraded=('L_T_degraded',), L_T_shed=('L_T_shed',), L_Q_degraded=('L_Q_degraded',),
    L_F_formed=('L_F_nucleation',))                   # v2 summed nucleation and elongation


def migrate_v2_tail(tail36, names36):
    """Archived v2 tail -> v3 tail. Only from the exact v2 schema; every old state and ledger is kept.

    New pool K_lys starts at 0: no cargo is invented, the module's KCNQ2 total is unchanged, and K_lys relaxes to its
    quasi-steady value with the hydrolysis time (a declared transient). Ledgers without a v2 predecessor start at 0;
    they are listed in the report, and per-state balances are valid from the migration point onwards.
    """
    if tuple(names36) != V2_STATE:
        raise ValueError('not the v2 schema of data/2026-11-26-endolysosome-N1113: migration refused')
    y = np.asarray(tail36, float)
    if y.shape != (len(V2_STATE),) or not np.isfinite(y).all():
        raise ValueError('v2 tail must be 36 finite numbers')
    out = np.zeros(len(EL.STATE))
    for n in V2_STATE[:18]:
        out[EL.IX[n]] = y[V2_STATE.index(n)]
    for old, new in V2_LEDGER_MAP.items():
        for n in new:
            out[EL.IX[n]] = y[V2_STATE.index(old)]
    mapped = {n for new in V2_LEDGER_MAP.values() for n in new}
    report = dict(physical_copied=list(V2_STATE[:18]), new_physical_zero=['K_lys'],
                  ledger_map={k: list(v) for k, v in V2_LEDGER_MAP.items()},
                  ledgers_without_v2_history=[n for n in EL.LEDGERS if n not in mapped],
                  lossy=dict(L_lys_turnover='soma and process were summed in v2; carried in L_lys_turn_soma',
                             L_F_formed='nucleation and elongation were summed in v2; carried in L_F_nucleation'),
                  kcnq2_total_before=float(sum(y[V2_STATE.index(n)] for n in ('K_surface', 'K_endosome', 'K_late'))),
                  kcnq2_total_after=float(sum(out[EL.IX[n]] for n in ('K_surface', 'K_endosome', 'K_late', 'K_lys'))))
    return out, report


def contract():
    """Machine-readable statement of the early-entry contract and of what Codex should test on the real host."""
    return dict(
        branch_version=VERSION, module_version=EL.VERSION, modes=list(MODES),
        early_factor=dict(
            name=EARLY_FACTOR, call='EndolysosomeBranch.early_factors(tail)', unit='dimensionless',
            domain='>= 0; 1 at the module reference; may exceed 1 when free lysosomes exceed the reference (not clipped)',
            definition='free somatic lysosomes x (1 - fibril occupancy) / reference x TMEM106B fusion factor',
            excludes='the schedule fusion support and the host positional term',
            host_use='E_new = fusion_schedule * E_conn * factor replaces "encounter" ONLY in the lysosomal share of '
                     'aggregate clearance: aggregate = (1 - f_a) * UPS + f_a * E_new * max(z72, 0)',
            host_owned='f_a, clearance coefficients, feedback switch (nv[25]), E_conn = (1 - w) + w * pos at the first '
                       'connection (stored by the host with the branch configuration and restored at restart)',
            order='before _network_rhs evaluates aggregate clearance, hence before work_loss, proteostasis_budget, '
                  'work_budget and before ledgers 19, 46, 267, 268 and ATP / ADP are written',
            depends_on='the tail (module states) only; pure function, no side effects',
            must_not_change='soluble TDP-43, ferritin, NCOA4, the amino-acid queue, queue 73-74',
            off='modes "off" and "observer" return no factor: the previous host right-hand side, bit for bit'),
        fusion_schedule='the same number goes to the host term and to tail_rhs(..., schedule_controls={"fusion": x})',
        tail=dict(states=len(EL.STATE), physical=EL.NP, ledgers=EL.NF, schema_sha256=schema()['sha256'],
                  first_connection='tail = module reference; connection signals read from the host state',
                  restart='tail and configuration restored and checked; the reference is not rebuilt',
                  migration='migrate_v2_tail(): only from the archived 36-state v2 schema'),
        late_corrections='none',
        host_side_acceptance=[
            'OFF: branch off -> host derivative identical to the build without the branch',
            'observer: factor absent -> host derivative identical; tail derivative finite',
            'points away from the reference: fusion_schedule 1, 0.5, 0; factor below and above 1; zero aggregates; '
            'feedback switched off',
            'at every such point: aggregate states and labelled copies obey the same multiplier; ledgers TDP_removed and '
            'aggregate_clearance_cumulative receive the same flux; soma_TDP_UPS_cleared_lineage + '
            'soma_TDP_nonUPS_cleared_lineage - TDP_removed has zero derivative; ATP + ADP conserved by the clearance cost',
            'soluble TDP-43, ferritin labels and NCOA4 derivatives unchanged by the factor',
            'two-part restart equals the continuous run; incompatible configuration is rejected',
            'N11.1.1 and N11.1.3 together: result independent of the order in which the branches are registered'],
        not_verified_here='every identity that needs the host right-hand side; this set contains only module-side tests '
                          'and a test double of the two host lines (validated against the host only by the archived W0 '
                          'finite difference of 2026-11-27)',
        owners=OWNERS, resources=RESOURCES)
