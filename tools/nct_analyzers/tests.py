"""[claude] 2026-11-28. Acceptance checks of the name-based analysis layer (N07.2.1; task of Codex, section 6).  No ODE is integrated.

Usage: python -B tools/nct_analyzers/tests.py --only 4,7,8,9 --output <new-directory>
Full historical checks require the original research inputs.

The script reads saved results and builds synthetic arrays.  It writes only into --output and never replaces a file it did not write.
Statuses of a check: passed / failed / not_assessed.  Synthetic inputs are marked as such in the results.
"""
import argparse
import gc
import json
import sys
import time
import traceback
from pathlib import Path
import numpy as np

B = Path(__file__).resolve().parent
BASELINE_MODULES = set(sys.modules)
sys.path.insert(0, str(B))
import schema as sc          # noqa: E402
import metrics as mt         # noqa: E402
import compare as cmp        # noqa: E402
import runs as rn            # noqa: E402
from schema import SchemaError   # noqa: E402
from output import Output, jsonable   # noqa: E402

READER_MODULES = sorted(set(sys.modules) - BASELINE_MODULES)
CHECKS = []
REDUCTION_TOLERANCE = 1e-12     # declared before the run: reductions (mean, range, least-squares trend) repeat the same formula on the same arrays;
#                                 exact equality is expected, 1e-12 relative is the allowance for a different LAPACK / summation order of another numpy build


def check(number, title, inputs):
    def deco(fn):
        CHECKS.append((number, title, inputs, fn))
        return fn
    return deco


def refusal(fn, *needles):
    """The call must be refused with SchemaError; returns the message.  An accepted call is a failure of the check."""
    try:
        fn()
    except SchemaError as e:
        msg = str(e)
        if needles and not any(n in msg for n in needles):
            raise AssertionError('refused for another reason: %s' % msg)
        return msg
    raise AssertionError('wrong input was accepted')


def same(a, b):
    return jsonable(a) == jsonable(b)


def relerr(a, b):
    a, b = float(a), float(b)
    return 0. if a == b else abs(a - b) / max(abs(a), abs(b), 1e-300)


# ------------------------------------------------------------------------------------------------------- synthetic kit
HOST = ['nuclear_intact_TDP_fraction'] + list(mt.NEURON) + ['elongation_GTP_hydrolyzed_uM', 'NDPK_forward_uM', 'NDPK_reverse_uM', 'local_translation_GTP_uM',
                                                          'soma_Na_bath_added_uM', 'process_K_axial_amount_uM_um3']
RIB_FIELDS = ('nuclear_free', 'XPO1_RanGTP_nuclear', 'XPO1_RanGTP_cytoplasmic', 'cytoplasmic_free')
EXPORT = (['nrt_RNA_%s_%s_uM' % (g, f) for g in ('GA', 'GB') for f in sc.RNA_FIELDS] + ['nrt_protein_GA_%s_uM' % f for f in sc.PROTEIN_FIELDS]
          + ['nrt_pre%s_%s_uM' % (s, f) for s in ('40S', '60S') for f in RIB_FIELDS] + list(mt.NRT_CARRIERS) + ['nrt_synthetic_counter_%d_uM' % i for i in range(7)])
NCT_NAMES = [mt.nct(s) for s in mt.SPECIES + mt.COUNTERS]
SUPPORTS = dict(values={k: 1. for k in rn.SUPPORT_NAMES}, source='synthetic')
FORCING = dict(activity=dict(branch='rest', source='synthetic'), oxidant=dict(factor=None, source='synthetic'))


def synth_config(competitor='positive', r=.25, export=True):
    nct = dict(nuclear_to_cytoplasmic_volume=r, pore_load_half_uM=10., passive_Ran_permeability_s_inv=.001, RanGAP_s_inv=.1, Ran_release_uM_inv_s=.2,
               CAS_assembly_uM_inv2_s=.2, dissociation_s_inv=.005, association_uM_inv_s=.05, passive_TDP_permeability_s_inv=1e-5, facilitated_permeability_s_inv=.05)
    if competitor != 'absent':
        nct['competitor_total_uM'] = 0. if competitor == 'zero' else 1.
    cfg = dict(nuclear_transport=nct, geometry=dict(soma_volume_um3=1000., process_radius_um=.5, process_length_um=100., process_accessible_fraction=.1),
               translation_substrates=dict(elongation_half_GTP_uM=50., GTP0_uM=400., other_basal_GTP_use_uM_s=0.), substrate_reference=[.005, 1e-8, 3000., 10.],
               local_translation_effective=[0.] * 16 + [300.])
    if export:
        cfg['RNA_export'] = dict(RNA_pore_load_weight=1., ribosome_pore_load_weight=10., XPO1_Ran_units_per_particle=2., RP_Ran_release_uM_inv_s=.2)
    return cfg


def make_run(names, state, t, config, blocks=None, label='synthetic', supports=SUPPORTS, forcing=FORCING, complete=True, fingerprint=None):
    table = sc.synthetic_table(names, blocks)
    h = sc.payload_sha256(t, state)
    p = sc.build_passport('synthetic', table, dict(version='synthetic', sha256=table.physical_sha256, count=len(names)), config, dict(kind='array', sha256=h, synthetic=True),
                          t, transport_supports=json.loads(json.dumps(supports)), time_origin_s=float(t[0]), forcing=json.loads(json.dumps(forcing)), config_complete=complete,
                          fingerprint=fingerprint)
    sc.validate(p, table, t, state, check_payload=h)
    return mt.Run(p, table, t, state, label=label)


class Synth:
    def __init__(self, competitor='positive', r=.25, rows=6, seed=1, front=(), mid=(), export=True, t=None):
        self.names = list(front) + HOST + NCT_NAMES + (list(sc.COMPETITOR_NAMES) if competitor != 'absent' else []) + list(mid) + (EXPORT if export else [])
        rng = np.random.default_rng(seed)
        base = HOST + NCT_NAMES + list(sc.COMPETITOR_NAMES) + EXPORT
        values = dict(zip(base, rng.uniform(.1, 1., (len(base), rows))))           # the same numbers for a name in every layout
        extra = np.random.default_rng(seed + 1000)
        self.state = np.column_stack([values[n] if n in values else extra.uniform(5., 9., rows) for n in self.names])
        self.t = np.linspace(0., 10., rows) if t is None else np.asarray(t, float)
        self.config = synth_config(competitor, r, export)
        if competitor == 'zero':
            for n in sc.COMPETITOR_NAMES:
                self.set(n, 0.)

    def set(self, name, value):
        self.state[:, self.names.index(name)] = value

    def run(self, label='synthetic'):
        return make_run(self.names, self.state, self.t, self.config, label=label)


def all_metrics(run, budget_window=None):
    out = dict(transport=mt.transport_metrics(run), conserved=mt.conserved_amounts(run), gradient=mt.rangtp_gradient_balance(run), parameters=mt.effective_parameters(run))
    lo, hi = budget_window or (run.time_s[0], run.time_s[-1])
    out['budget'] = mt.gtp_budget(run, lo, hi)
    return jsonable(out)


# ------------------------------------------------------------------------------------------------------------- check 1
@check(1, 'Historical regression on the old base / Supply / carbon runs', 'real')
def historical_regression(ctx):
    sys.path.insert(0, str(rn.SERIES))
    import observe as ob          # archival reader of the series (positional); imported only here, for the regression
    import common as c
    proto = c.read('protocol')
    st = proto['preparation']['stationarity']
    saved = c.read('prep_assessment_h168')
    out = dict(combinations={}, declared_reduction_tolerance=REDUCTION_TOLERANCE, exact_series_compared=0, exact_series_differing=0, reductions_compared=0,
               max_reduction_error=0., definition_changes={}, initial_states_by_name={})
    first = {}
    for combo in ('legacy_base', 'nominal_redox', 'effective_carbon'):
        kind = combo.split('_')[1]
        stages = [rn.series_run('prep_%s_h%d' % (combo, h)) for h in (24, 72, 168)]
        run = cmp.chain(stages)
        old = ob.prep_chain(combo, 168, rn.snapshot_sources()['manifest_sha256'])
        assert np.array_equal(old['time_s'], run.time_s) and np.array_equal(old['state'], run.state), 'chain differs from the archival chain'
        cols, cfg = c.read('columns_' + kind, ob.RUNS), c.read('config_' + combo, ob.RUNS)
        r, kp = ob.nct_parameters(old['stages'][0])
        o_old, _ = ob.observables(old['state'], cols, cfg['nuclear_transport_offset'], r, kp)
        c_old = ob.counters(old['state'], cols, cfg['nuclear_transport_offset'])
        o_new, _, status = mt.observables(run)
        c_new = mt.counters(run)
        rows, differing = {}, []
        for k, y in list(o_old.items()) + list(c_old.items()):
            new = (o_new if k in o_old else c_new).get(mt.HISTORICAL_NAMES.get(k, k))
            out['exact_series_compared'] += 1
            if new is None:
                differing.append(k + ' (not produced by the new layer)')
                continue
            if np.array_equal(y, new):
                rows[k] = 'bitwise equal'
            elif k == 'RanGTP_gradient_N_over_C':
                m = ~np.isnan(new)
                rows[k] = 'bitwise equal at %d points; %d points with zero cytoplasmic RanGTP: historical value %.3g (division by the floor 1e-300), new value undefined' % (
                    int(m.sum()), int((~m).sum()), float(y[~m].max()) if (~m).any() else 0.)
                if not np.array_equal(y[m], new[m]):
                    differing.append(k)
            else:
                differing.append(k)
                rows[k] = 'max abs difference %.3g' % float(np.max(np.abs(y - new)))
        out['exact_series_differing'] += len(differing)
        # reductions: the stationarity windows of the saved assessment
        th = run.time_s / 3600.
        keys = list(proto['preparation']['key_observables']['core']) + list(proto['preparation']['key_observables'].get(kind, []))
        series, unresolved = {}, []
        for n in keys:
            name = mt.HISTORICAL_NAMES.get(n, n)
            if name in o_new:
                series[n] = o_new[name]
            elif run.has(name):
                series[n] = run.col(name)
            else:
                unresolved.append(n)
        res = cmp.stationarity(th, series, 168., st['window_h'], st['relative_range'], st['abs_relative_trend_per_day'])
        sv = saved['combinations'][combo]['observables']
        worst, marks = 0., 0
        for n, q in res.items():
            want = 'not_judged_below_floor' if not sv[n]['judged'] else 'stationary' if sv[n]['stationary'] else 'not_stationary'
            assert q['status'] == want, (combo, n, q['status'], want)
            marks += 1
            for w in ('previous_window', 'last_window'):
                for f in ('mean', 'relative_range', 'trend_per_day'):
                    worst = max(worst, relerr(q[w][f], sv[n][w][f]))
                    out['reductions_compared'] += 1
        out['max_reduction_error'] = max(out['max_reduction_error'], worst)
        failed_new = sorted(n for n, q in res.items() if q['status'] == 'not_stationary')
        assert failed_new == sorted(saved['combinations'][combo]['failed']), 'list of non-stationary observables differs from the saved assessment'
        tm = mt.transport_metrics(run)['values']
        out['definition_changes'][combo] = dict(
            pore_occupancy_historical_NCT_eight_carriers_end=float(tm['pore_occupancy_NCT_eight_carriers'][-1]), pore_occupancy_shared_end=float(tm['pore_occupancy_shared'][-1]),
            Ran_nuclear_fraction_historical_NCT_block_end=float(tm['Ran_nuclear_fraction_NCT_block'][-1]), Ran_nuclear_fraction_shared_pool_end=float(tm['Ran_nuclear_fraction_shared_pool'][-1]),
            note='the historical metrics keep their definition under a name that states the scope; the shared-pore and shared-pool metrics are new metrics, not replacements')
        out['combinations'][combo] = dict(rows=int(len(th)), states=int(run.state.shape[1]), series=rows, differing=differing, stationarity_marks_reproduced=marks,
                                          key_observables_unresolved=unresolved, non_stationary=failed_new, max_reduction_error=worst)
        first[combo] = stages[0]
        del stages, run, old
        gc.collect()
    # the initial states of different resource branches, by name instead of by a prefix of the vector
    same_initial = True
    for combo in ('nominal_redox', 'effective_carbon'):
        d = cmp.common_state_difference(first['legacy_base'], first[combo])
        sv = saved['initial_state_vs_legacy_base'][combo]
        out['initial_states_by_name'][combo] = dict(common_states=d['common_states'], differing=len(d['differing']), saved_differing=sv['differing_base_states'], only_in_this_branch=len(d['only_in_b']),
                                                     max_abs_difference=d['max_abs_difference'], saved_max_abs_difference=sv['max_abs_difference'])
        same_initial = same_initial and len(d['differing']) == sv['differing_base_states'] and d['max_abs_difference'] == sv['max_abs_difference'] and not d['only_in_a']
    ok = same_initial and out['exact_series_differing'] == 0 and out['max_reduction_error'] <= REDUCTION_TOLERANCE and not any(v['key_observables_unresolved'] for v in out['combinations'].values())
    return ok, out


# ------------------------------------------------------------------------------------------------------------- check 2
@check(2, 'All 18 strict pairs of the old series, read sequentially', 'real')
def strict_pairs(ctx):
    if ctx['skip_pairs']:
        return None, dict(reason='--skip-pairs: the 18 large pairs were not read in this call')
    saved = rn.read_json(rn.SERIES / 'load_analysis.json')['combinations']
    out = dict(pairs={}, negative=dict(ordinary_strict=[], strict_stricter=[]), mismatches=[], seconds={}, declared_rule={})
    for combo in rn.COMBOS:
        t0 = time.time()
        A = rn.series_run('load_%s_repeated' % combo)
        S = rn.series_run('load_%s_repeated_strict' % combo)
        res, X = {}, None
        for label, key in (('ordinary_strict', 'strict_pair'), ('strict_stricter', 'strict_vs_stricter')):
            if label == 'ordinary_strict':
                a, b = A, S
            else:
                a = b = A = None
                gc.collect()
                X = rn.series_run('load_%s_repeated_stricter' % combo)
                a, b = S, X
            p = cmp.strict_pair(a, b, mode='historical', expected_ledgers=16)
            sv = saved[combo][key]
            cmp_rows = dict(max_scaled=(p['max_scaled'], sv['max_scaled']), common_rows=(p['common_rows'], sv['common_rows']),
                            worst_state=(p['max_scaled_at']['saved_name'], sv['max_scaled_at']['column']), worst_time_h=(p['max_scaled_at']['time_h'], sv['max_scaled_at']['time_h']),
                            scaled_passed=(p['scaled_status'] == 'passed', sv['scaled_passed']), selected_max_relative=(p['selected_max_relative'], sv['selected_max_relative']),
                            selected_worst=(p['selected_worst'], sv['selected_worst']), selected_passed=(p['selected_status'] == 'passed', sv['selected_passed']),
                            rows_over_threshold=(p['rows_over_threshold'], sv['rows_over_threshold']), after_24h=(p['max_scaled_after_24h'], sv['max_scaled_after_24h']),
                            at_72h=(p['max_scaled_at_72h'], sv['max_scaled_at_72h']), ledgers_n=(p['exchange_ledgers']['n'], sv['exchange_ledgers']['n']),
                            ledgers_max=(p['exchange_ledgers']['max_scaled'], sv['exchange_ledgers']['max_scaled']), ledgers_worst=(p['exchange_ledgers']['worst'], sv['exchange_ledgers']['worst']),
                            other_states_max=(p['other_states']['max_scaled'], sv['other_states']['max_scaled']),
                            states_over_1e_5=(p['states_with_scaled_error_over_1e_5'], sv['states_with_scaled_error_over_1e_5']))
            bad = [k for k, (x, y) in cmp_rows.items() if x != y]
            if bad:
                out['mismatches'].append(dict(combination=combo, pair=label, fields=bad, values={k: jsonable(cmp_rows[k]) for k in bad}))
            if p['scaled_status'] != 'passed':
                out['negative'][label].append(combo)
            # the declared rule on the same pair: how many rows it compares and whether the grids coincide exactly
            ka = a.time_s - a.passport['time']['origin_s']
            try:
                q = cmp.strict_pair(a, b, mode='declared', expected_ledgers=16)
                d = dict(common_rows=q['common_rows'], grids_identical=q['alignment']['grids_identical'], only_in_a=q['alignment']['only_in_a'], only_in_b=q['alignment']['only_in_b'],
                         max_scaled=q.get('max_scaled'), scaled_status=q['scaled_status'], worst=q.get('max_scaled_at'), rows_over_threshold=q.get('rows_over_threshold'),
                         selected_max_relative=q.get('selected_max_relative'), selected_status=q.get('selected_status'),
                         rows_the_historical_rule_did_not_compare=q['common_rows'] - p['common_rows'], status_differs_from_historical=bool(q['scaled_status'] != p['scaled_status']),
                         max_scaled_over_historical=(q['max_scaled'] / p['max_scaled']) if q.get('max_scaled') is not None and p['max_scaled'] > 0 else None)
            except SchemaError as e:
                d = dict(refused=str(e))
            d['rounding_to_1_ms_merges_distinct_times'] = cmp.rounding_audit(ka)['merged']
            res[label] = dict(max_scaled=p['max_scaled'], status=p['scaled_status'], worst=p['max_scaled_at'], selected_max_relative=p['selected_max_relative'], selected_status=p['selected_status'],
                              common_rows=p['common_rows'], rows=[p['rows_a'], p['rows_b']], rows_over_threshold=p['rows_over_threshold'], ledgers=[dict(ledger=q['ledger'], max_scaled=q['max_scaled'], status=q['status']) for q in p['exchange_ledgers']['rows']],
                              other_states=p['other_states'], declared_rule=d, compatibility_notes=p['notes'])
        out['pairs'][combo] = res
        out['seconds'][combo] = round(time.time() - t0, 1)
        S = X = a = b = None
        gc.collect()
        print('   pair %-16s %.1f s  ordinary/strict %.4g  strict/stricter %.4g' % (combo, out['seconds'][combo], res['ordinary_strict']['max_scaled'], res['strict_stricter']['max_scaled']), flush=True)
    worst = max(out['pairs'], key=lambda k: out['pairs'][k]['strict_stricter']['max_scaled'])
    out['worst_strict_stricter'] = dict(combination=worst, max_scaled=out['pairs'][worst]['strict_stricter']['max_scaled'])
    out['counts'] = dict(pairs=2 * len(out['pairs']), negative_ordinary_strict=len(out['negative']['ordinary_strict']), negative_strict_stricter=len(out['negative']['strict_stricter']))
    rows = [(c, l, v[l]['declared_rule']) for c, v in out['pairs'].items() for l in ('ordinary_strict', 'strict_stricter')]
    out['declared_rule'] = dict(
        note='diagnosis under the declared alignment rule exact-1 (every saved row, no rounding of time); it changes none of the historical marks above',
        rows_the_historical_rule_did_not_compare=sorted({d.get('rows_the_historical_rule_did_not_compare') for _, _, d in rows}, key=str),
        negative=dict(ordinary_strict=[c for c, l, d in rows if l == 'ordinary_strict' and d.get('scaled_status') == 'failed'],
                      strict_stricter=[c for c, l, d in rows if l == 'strict_stricter' and d.get('scaled_status') == 'failed']),
        pairs_whose_status_differs=[dict(combination=c, pair=l, declared=d.get('scaled_status'), max_scaled=d.get('max_scaled')) for c, l, d in rows if d.get('status_differs_from_historical')],
        largest_ratio_to_the_historical_value=max((d.get('max_scaled_over_historical') or 0.) for _, _, d in rows), refused=[(c, l, d['refused']) for c, l, d in rows if 'refused' in d])
    ok = (not out['mismatches'] and out['counts'] == dict(pairs=18, negative_ordinary_strict=7, negative_strict_stricter=3)
          and worst == 'nominal_base' and abs(out['worst_strict_stricter']['max_scaled'] - 2.9256466e-4) < 5e-12)
    return ok, out



# ------------------------------------------------------------------------------------------------------------- check 3
@check(3, 'Three new resource schemas 4435 / 4507 / 4542 (short traces of Codex)', 'real')
def new_schemas(ctx):
    out = dict(runs={}, routes={})
    ok = True
    for name, states in (('live_on', 4435), ('live_on_redox', 4507), ('live_on_carbon', 4542)):
        run = rn.codex_run(name)
        tb = run.table
        idx = tb.indices(sc.COMPETITOR_NAMES)
        b = sc.table_from_schema(run.passport['schema'], rn.LIVE_LAYOUT, rn.LIVE_API)        # route B on the layout file as it is now
        out['routes'][name] = dict(route_used=tb.origin.get('route'), route_B_now_agrees=bool(b.physical == tb.physical and b.analysis == tb.analysis))
        m = mt.transport_metrics(run)
        ca = mt.conserved_amounts(run)
        drift = mt.drift({k: ca['values'][k] for k in ca['conserved']})
        g = mt.rangtp_gradient_balance(run)
        st = cmp.stationarity(run.time_s / 3600., dict(nuclear_TDP_fraction=m['values']['nuclear_TDP_fraction']), run.time_s[-1] / 3600., 72., .01, .001)
        bud = mt.gtp_budget(run, run.time_s[0], run.time_s[-1])
        row = dict(states=int(run.state.shape[1]), rows=int(len(run.time_s)), duration_s=float(run.time_s[-1]), competitor=run.competitor,
                   competitor_states=[dict(index=i, name=n, first=float(run.state[0, i]), last=float(run.state[-1, i])) for i, n in zip(idx, sc.COMPETITOR_NAMES)],
                   block_before=tb.blocks[[x['name'] for x in tb.blocks].index('nuclear_transport_competitor') - 1]['name'],
                   block_after=tb.blocks[[x['name'] for x in tb.blocks].index('nuclear_transport_competitor') + 1]['name'],
                   resource_block=[x['name'] for x in tb.blocks if x['name'].startswith('shared_')],
                   competitor_metrics={k: float(m['values'][k][-1]) for k in ('competitor_total_uM', 'competitor_bound_uM', 'competitor_nuclear_amount_fraction', 'competitor_free_N_over_C')},
                   conserved_drift=drift, max_conserved_drift=max(drift.values()),
                   effective_competitor_parameters=mt.effective_parameters(run)['competitor'],
                   long_window_stationarity=st['nuclear_TDP_fraction'], gradient_stationary_check=g['stationary'], gradient_integral_balance=g['integral_balance'],
                   rounding_to_1_ms_would_merge=cmp.rounding_audit(run.time_s), GTP_budget={k: bud[k] for k in ('window_s', 'closure', 'NDPK_net', 'elongation', 'Ran_net_RCC1_exchange', 'local_transfer', 'dGTP_dt', 'NDPK_extra_basal_use_in_sizing')},
                   passport_limitations=run.passport['limitations'], passport_restoration=run.passport['restoration'], fingerprint_link=run.passport['checkpoint']['fingerprint_link'])
        good = (row['states'] == states and row['max_conserved_drift'] < 1e-12 and st['nuclear_TDP_fraction']['status'] == 'not_assessed'
                and g['stationary']['status'] in ('not_applicable', 'assessed') and abs(bud['closure']) < 1e-9 and out['routes'][name]['route_B_now_agrees']
                and row['block_before'] == 'nuclear_transport' and row['block_after'].startswith('RNA_export'))
        ok = ok and good
        out['runs'][name] = row
        ctx['passports'][name] = run.passport
    # the short strict pair of Codex under the declared rule; long windows must stay not assessed
    a, b = rn.codex_run('live_on'), rn.codex_run('live_on_strict')
    p = cmp.strict_pair(a, b, mode='declared')
    out['short_strict_pair'] = dict(max_scaled=p['max_scaled'], scaled_status=p['scaled_status'], common_rows=p['common_rows'], alignment=p['alignment'],
                                    max_scaled_after_24h=p['max_scaled_after_24h'], max_scaled_at_72h=p['max_scaled_at_72h'], selected_status=p['selected_status'],
                                    selected_reason=p.get('selected_reason'), status=p['status'],
                                    note='Codex reported 1.7498e-08 for this pair with the finer run in the denominator; the historical criterion divides by 1 + |coarse|')
    ok = ok and p['scaled_status'] == 'passed' and isinstance(p['max_scaled_after_24h'], dict) and isinstance(p['max_scaled_at_72h'], dict)
    out['old_schema_untouched'] = dict(live_off_states=int(rn.codex_run('live_off').state.shape[1]), live_off_competitor=rn.codex_run('live_off').competitor)
    return ok, out


# ------------------------------------------------------------------------------------------------------------- check 4
@check(4, 'Column permutation', 'synthetic')
def permutation(ctx):
    s = Synth(seed=4, rows=9)
    run = s.run()
    ref = all_metrics(run)
    rng = np.random.default_rng(44)
    perm = rng.permutation(len(s.names))
    names_p, state_p = [s.names[i] for i in perm], s.state[:, perm]
    run_p = make_run(names_p, state_p, s.t, s.config)
    atomic = same(ref, all_metrics(run_p))
    out = dict(states=len(s.names), moved=int((perm != np.arange(len(perm))).sum()), atomic_permutation_gives_identical_results=atomic)
    table, passport = run.table, run.passport
    out['array_only_permuted'] = refusal(lambda: sc.validate(passport, table, s.t, state_p, check_payload=sc.payload_sha256(s.t, state_p)), 'payload')
    out['names_permuted_old_hash_kept'] = refusal(lambda: sc.validate(passport, sc.synthetic_table(names_p), s.t, state_p), 'hashes differ')
    old_schema = dict(passport, names=dict(run_p.passport['names']), trajectory=run_p.passport['trajectory'])        # new names, but the schema hash of the old order
    out['schema_hash_of_old_order_kept'] = refusal(lambda: sc.validate(dict(old_schema, kind='saved run'), sc.synthetic_table(names_p), s.t, state_p), 'schema hash')
    out['note'] = 'a check of the reader; it permits neither reordering of the running ODE nor migration of checkpoints'
    return atomic, out


# ------------------------------------------------------------------------------------------------------------- check 5
@check(5, 'Ambiguous names', 'real + synthetic')
def ambiguous(ctx):
    out = {}
    ok = True
    for kind in rn.RES:
        cols = rn.read_json(rn.RUNS / ('columns_%s.json' % kind))
        naive = {n: i for i, n in enumerate(cols)}
        cp = rn.read_json(rn.RUNS / ('prep_legacy_%s_h24_checkpoint.json' % kind))
        tb = rn.series_table(kind, cp['state_schema'])
        dup = len(cols) - len(naive)
        i_rna, i_prot = tb.index('nrt_RNA_RPSA_nuclear_free_uM'), tb.index('nrt_protein_RPSA_nuclear_free_uM')
        out[kind] = dict(states=len(cols), duplicate_saved_names=dup, columns_lost_by_a_plain_dictionary=dup, unique_analysis_names=len(set(tb.analysis)),
                         example=dict(saved_name='nrt_RPSA_nuclear_free_uM', RNA_index=i_rna, protein_index=i_prot, plain_dictionary_returns=naive['nrt_RPSA_nuclear_free_uM']),
                         saved_columns_hash=tb.saved_sha256, physical_hash=tb.physical_sha256, analysis_hash=tb.analysis_sha256, split=tb.origin['export_split'])
        ok = ok and dup == 160 and len(set(tb.analysis)) == len(cols) and i_rna != i_prot and tb.saved[i_rna] == tb.saved[i_prot] == 'nrt_RPSA_nuclear_free_uM'
    run = rn.series_run('prep_legacy_base_h24')
    a, b = run.col('nrt_RNA_RPSA_nuclear_free_uM'), run.col('nrt_protein_RPSA_nuclear_free_uM')
    out['the_two_columns_hold_different_numbers'] = dict(RNA_end=float(a[-1]), protein_end=float(b[-1]), differ=bool(not np.array_equal(a, b)))
    ok = ok and not np.array_equal(a, b)
    s = Synth(seed=5)
    out['unknown_duplicate_outside_the_export_block'] = refusal(lambda: sc.synthetic_table(s.names + ['ATP_uM']), 'not unique')
    blocks = [dict(name='head', start=0, size=4), dict(name='RNA_export_minimal', start=4, size=10)]
    broken = ['a', 'b', 'c', 'ATP_uM'] + ['nrt_GA_%s_uM' % f for f in sc.RNA_FIELDS] + ['nrt_GA_nuclear_free_uM', 'ATP_uM']
    out['duplicate_that_the_reviewed_split_does_not_explain'] = refusal(lambda: sc.analysis_from_saved(broken, blocks), 'ambiguous names remain')
    out['export_block_without_the_documented_structure'] = refusal(lambda: sc.split_export_labels(['nrt_x_uM'] * 8, 0, 8), 'without RNA records')
    return ok, out


# ------------------------------------------------------------------------------------------------------------- check 6
@check(6, 'Wrong inputs are refused', 'real + synthetic')
def wrong_inputs(ctx):
    out = {}
    cols = rn.read_json(rn.RUNS / 'columns_base.json')
    schema = rn.read_json(rn.RUNS / 'prep_legacy_base_h24_checkpoint.json')['state_schema']
    out['wrong_schema_hash'] = refusal(lambda: sc.table_from_saved(dict(schema, sha256='0' * 64), cols, rn.SNAP_LAYOUT, rn.SNAP_API), 'do not lead')
    out['wrong_schema_hash_route_B'] = refusal(lambda: sc.table_from_schema(dict(schema, sha256='0' * 64), rn.SNAP_LAYOUT, rn.SNAP_API), 'no reviewed block combination')
    out['one_name_missing'] = refusal(lambda: sc.table_from_saved(schema, cols[:-1], rn.SNAP_LAYOUT, rn.SNAP_API), 'column names')
    swapped = list(cols)
    swapped[100], swapped[101] = swapped[101], swapped[100]
    out['two_names_swapped'] = refusal(lambda: sc.table_from_saved(schema, swapped, rn.SNAP_LAYOUT, rn.SNAP_API))
    s = Synth(seed=6)
    run = s.run()
    p, tb = run.passport, run.table
    out['array_with_one_column_less'] = refusal(lambda: sc.validate(p, tb, s.t, s.state[:, :-1]), 'columns')
    out['time_of_another_length'] = refusal(lambda: sc.validate(p, tb, s.t[:-1], s.state), 'time has')
    for field in sc.REQUIRED:
        out['passport_without_' + field] = refusal(lambda f=field: sc.validate({k: v for k, v in p.items() if k != f}, tb, s.t, s.state), 'mandatory field')
    bad = s.state.copy()
    bad[2, 5] = np.nan
    out['non_finite_state'] = refusal(lambda: sc.validate(p, tb, s.t, bad), 'non-finite')
    out['time_decreases'] = refusal(lambda: sc.validate(p, tb, s.t[::-1].copy(), s.state), 'decreases')
    out['payload_of_another_file'] = refusal(lambda: sc.validate(p, tb, s.t, s.state, check_payload='f' * 64), 'payload')
    three = [n for n in s.names if n != sc.COMPETITOR_NAMES[3]]
    keep = [i for i, n in enumerate(s.names) if n != sc.COMPETITOR_NAMES[3]]
    out['three_competitor_states_instead_of_four'] = refusal(lambda: make_run(three, s.state[:, keep], s.t, s.config), 'instead of four')
    absent = Synth('absent', seed=6)
    out['competitor_declared_but_no_states'] = refusal(lambda: make_run(absent.names, absent.state, absent.t, s.config), 'of its 4 states')
    out['competitor_states_but_branch_switched_off'] = refusal(lambda: make_run(s.names, s.state, s.t, absent.config), 'switches the branch off')
    no_export_cfg = {k: v for k, v in s.config.items() if k != 'RNA_export'}
    out['export_block_without_parameters'] = refusal(lambda: make_run(s.names, s.state, s.t, no_export_cfg), 'declared without metadata')
    no_nct_cfg = {k: v for k, v in s.config.items() if k != 'nuclear_transport'}
    out['transport_block_without_parameters'] = refusal(lambda: make_run(s.names, s.state, s.t, no_nct_cfg), 'declared without metadata')
    no_r = json.loads(json.dumps(s.config))
    del no_r['nuclear_transport']['nuclear_to_cytoplasmic_volume']
    out['no_volume_ratio'] = refusal(lambda: make_run(s.names, s.state, s.t, no_r), 'volume ratio')
    out['no_supports_for_the_gradient_balance'] = mt.rangtp_gradient_balance(make_run(s.names, s.state, s.t, s.config, supports=None))
    assert out['no_supports_for_the_gradient_balance'].get('status') == 'undefined'
    # strict pairs
    zero = Synth('zero', seed=6)
    out['strict_pair_absent_vs_zero_competitor'] = refusal(lambda: cmp.strict_pair(absent.run(), zero.run()), 'not a strict pair')
    out['strict_pair_real_absent_vs_positive'] = refusal(lambda: cmp.strict_pair(rn.codex_run('live_off'), rn.codex_run('live_on')), 'not a strict pair')
    other = Synth(seed=6)
    other.config['nuclear_transport']['RanGAP_s_inv'] = .2
    out['strict_pair_different_parameters'] = refusal(lambda: cmp.strict_pair(s.run(), other.run()), 'parameters differ')
    moved = Synth(seed=6)
    moved.state[0, 3] += 1e-9
    out['strict_pair_different_initial_state'] = refusal(lambda: cmp.strict_pair(s.run(), moved.run()), 'same state')
    shifted = Synth(seed=6, t=np.linspace(5., 15., 6))
    out['strict_pair_different_time_origin'] = refusal(lambda: cmp.strict_pair(s.run(), shifted.run()), 'time origin')
    # stage joints
    a, c_ = rn.series_run('prep_legacy_base_h24'), rn.series_run('prep_legacy_base_h168')
    out['stage_joint_real_h24_then_h168'] = refusal(lambda: cmp.chain([a, c_]), 'stage joint')
    s2 = Synth(seed=6, t=np.linspace(10., 20., 6))
    out['stage_joint_state_jump'] = refusal(lambda: cmp.chain([s.run('first'), s2.run('second')]), 'stage joint')
    out['control_of_another_preparation'] = refusal(lambda: cmp.paired_difference(s.run(), moved.run(), ['nuclear_TDP_fraction']), 'not a load / control pair')
    out['unknown_run_name'] = refusal(lambda: rn.codex_run('live_none'), 'unknown')
    out['metric_needs_missing_state'] = refusal(lambda: make_run([n for n in s.names if n != 'nuclear_intact_TDP_fraction'], s.state[:, 1:], s.t, s.config).col('nuclear_intact_TDP_fraction'), 'required state')
    return True, dict(refusals=len(out), messages=out)


# ------------------------------------------------------------------------------------------------------------- check 7
@check(7, 'Optional competitor, unrelated columns, geometry', 'synthetic')
def optional_geometry(ctx):
    out = {}
    runs = {k: Synth(k, seed=7).run() for k in ('absent', 'zero', 'positive')}
    keys = ('competitor_total_uM', 'competitor_bound_uM', 'competitor_nuclear_amount_fraction', 'competitor_free_N_over_C')
    comp = {}
    for k, run in runs.items():
        m = mt.transport_metrics(run)
        comp[k] = {q: ('value' if q in m['values'] else m['status'][q]['status']) for q in keys}
        comp[k]['competitor'] = m['competitor']
        comp[k]['in_KPNA_conservation'] = len(mt.conserved_amounts(run)['conserved'])
    out['three_states_of_the_branch'] = comp
    ok = (comp['absent']['competitor_total_uM'] == 'not_applicable' and comp['zero']['competitor_total_uM'] == 'value' and comp['zero']['competitor_nuclear_amount_fraction'] == 'undefined'
          and comp['zero']['competitor_free_N_over_C'] == 'undefined' and all(comp['positive'][q] == 'value' for q in keys))
    zero = mt.transport_metrics(runs['zero'])
    out['zero_pool_reason'] = zero['status']['competitor_nuclear_amount_fraction']
    ok = ok and float(zero['values']['competitor_total_uM'].max()) == 0. and not np.isinf(np.asarray(list(jsonable(zero['values']['competitor_total_uM'])), float)).any()
    # the branch does not change the common metrics of the same numbers
    a, p = mt.transport_metrics(runs['absent'])['values'], mt.transport_metrics(runs['positive'])['values']
    unaffected = [k for k in a if k in p and np.array_equal(a[k], p[k])]
    out['metrics_equal_without_and_with_competitor'] = sorted(unaffected)
    out['metrics_changed_by_the_competitor'] = sorted(k for k in a if k in p and not np.array_equal(a[k], p[k]))
    ok = ok and set(out['metrics_changed_by_the_competitor']) == {'pore_load_shared_uM', 'pore_occupancy_shared', 'pore_gate_shared'} and 'pore_occupancy_NCT_eight_carriers' in unaffected
    d = cmp.common_state_difference(runs['absent'], runs['positive'])
    out['common_states_of_two_schemas_by_name'] = dict(common=d['common_states'], differing=d['differing'], only_in_the_second=d['only_in_b'])
    ok = ok and d['differing'] == [] and d['only_in_b'] == list(sc.COMPETITOR_NAMES) and d['only_in_a'] == []
    # unrelated declared columns in front and in the middle
    ref = all_metrics(Synth(seed=7).run())
    wide = Synth(seed=7, front=('unrelated_front_a', 'unrelated_front_b'), mid=('unrelated_mid_%d' % i for i in range(5)))
    out['unrelated_columns_do_not_shift_the_metrics'] = same(ref, all_metrics(wide.run()))
    ok = ok and out['unrelated_columns_do_not_shift_the_metrics']
    # geometry: the same amounts with another volume ratio
    r1, r2 = Synth(seed=7, r=.25).run(), Synth(seed=7, r=.5).run()
    m1, m2 = mt.transport_metrics(r1)['values'], mt.transport_metrics(r2)['values']
    c1, c2 = mt.conserved_amounts(r1)['values'], mt.conserved_amounts(r2)['values']
    geo = dict(amount_sums_identical=all(np.array_equal(c1[k], c2[k]) for k in c1), TDP_total_identical=bool(np.array_equal(m1['TDP_total_uM'], m2['TDP_total_uM'])),
               nuclear_fractions_of_amount_identical=bool(np.array_equal(m1['competitor_nuclear_amount_fraction'], m2['competitor_nuclear_amount_fraction'])
                                                          and np.array_equal(m1['Ran_nuclear_fraction_NCT_block'], m2['Ran_nuclear_fraction_NCT_block'])),
               nuclear_concentration_halves=bool(np.array_equal(m1['free_RanGTP_nuc_uM'], 2 * m2['free_RanGTP_nuc_uM']) and np.array_equal(m1['free_RanGDP_nuc_uM'], 2 * m2['free_RanGDP_nuc_uM'])),
               cytoplasmic_concentration_identical=bool(np.array_equal(m1['free_RanGTP_cyt_uM'], m2['free_RanGTP_cyt_uM'])),
               concentration_ratios_halve=bool(np.array_equal(m1['RanGTP_gradient_N_over_C'], 2 * m2['RanGTP_gradient_N_over_C']) and np.array_equal(m1['TDP_N_over_C'], 2 * m2['TDP_N_over_C'])
                                               and np.array_equal(m1['competitor_free_N_over_C'], 2 * m2['competitor_free_N_over_C'])),
               pore_load_changes=bool(not np.array_equal(m1['pore_load_shared_uM'], m2['pore_load_shared_uM'])))
    out['volume_ratio_0.25_against_0.5'] = geo
    ok = ok and all(geo.values())
    return ok, out


# ------------------------------------------------------------------------------------------------------------- check 8
REACTIONS = [  # (reactants, products) by species; the stoichiometry of transport_codex.fluxes and rna_transport_codex.chemistry, units = 2
    (['KPNA_c', 'KPNB1_c'], ['KPNA_KPNB1_c']), (['KPNA_KPNB1_c', 'TDP_c'], ['TDP_KPNA_KPNB1_c']), (['TDP_KPNA_KPNB1_c'], ['TDP_KPNA_KPNB1_n']),
    (['RanGTP_n', 'TDP_KPNA_KPNB1_n'], ['KPNB1_RanGTP_n', 'KPNA_n', 'TDP_n']), (['KPNB1_RanGTP_n'], ['KPNB1_RanGTP_c']), (['KPNB1_RanGTP_c'], ['KPNB1_c', 'RanGDP_c']),
    (['CAS_n', 'KPNA_n', 'RanGTP_n'], ['CAS_KPNA_RanGTP_n']), (['CAS_KPNA_RanGTP_n'], ['CAS_KPNA_RanGTP_c']), (['CAS_KPNA_RanGTP_c'], ['CAS_c', 'KPNA_c', 'RanGDP_c']),
    (['CAS_c'], ['CAS_n']), (['NTF2_c', 'RanGDP_c'], ['NTF2_RanGDP_c']), (['NTF2_RanGDP_c'], ['NTF2_RanGDP_n']), (['NTF2_RanGDP_n'], ['NTF2_n', 'RanGDP_n']),
    (['RanGDP_n'], ['RanGTP_n']), (['RanGTP_n'], ['RanGTP_c']), (['RanGTP_c'], ['RanGDP_c']),
    (['KPNA_KPNB1_c', 'X_c'], ['XAB_c']), (['XAB_c'], ['XAB_n']), (['RanGTP_n', 'XAB_n'], ['KPNB1_RanGTP_n', 'KPNA_n', 'X_n']), (['X_n'], ['X_c']),
    (['P_free_c', 'KPNB1_c'], ['P_KPNB1_c']), (['P_KPNB1_c'], ['P_KPNB1_n']), (['P_KPNB1_n', 'RanGTP_n'], ['P_free_n', 'KPNB1_RanGTP_n']),
    (['pre_free_n', 'XPO1_n', 'XPO1_n', 'RanGTP_n', 'RanGTP_n'], ['pre_XPO1_n']), (['pre_XPO1_n'], ['pre_XPO1_c']),
    (['pre_XPO1_c'], ['pre_free_c', 'XPO1_c', 'XPO1_c', 'RanGDP_c', 'RanGDP_c'])]
ALIAS = dict(X_c=sc.COMPETITOR_NAMES[0], X_n=sc.COMPETITOR_NAMES[1], XAB_c=sc.COMPETITOR_NAMES[2], XAB_n=sc.COMPETITOR_NAMES[3],
             P_free_c='nrt_protein_GA_cytoplasmic_free_uM', P_KPNB1_c='nrt_protein_GA_KPNB1_cytoplasmic_uM', P_KPNB1_n='nrt_protein_GA_KPNB1_nuclear_uM', P_free_n='nrt_protein_GA_nuclear_free_uM',
             pre_free_n='nrt_pre40S_nuclear_free_uM', pre_XPO1_n='nrt_pre40S_XPO1_RanGTP_nuclear_uM', pre_XPO1_c='nrt_pre40S_XPO1_RanGTP_cytoplasmic_uM', pre_free_c='nrt_pre40S_cytoplasmic_free_uM',
             XPO1_n='nrt_XPO1_nuclear_uM', XPO1_c='nrt_XPO1_cytoplasmic_uM')


def species_name(s):
    return ALIAS[s] if s in ALIAS else mt.nct(s)


@check(8, 'Physical budgets on hand-made examples', 'synthetic')
def budgets(ctx):
    out = {}
    ok = True
    # (a) conservation: random extents of every reaction, 60 steps
    s = Synth(seed=8, rows=60)
    rng = np.random.default_rng(88)
    for n in s.names:
        s.set(n, 5.)
    for row in range(1, 60):
        s.state[row] = s.state[row - 1]
        for reac, prod in REACTIONS:
            x = rng.uniform(0., .01)
            for q in reac:
                s.state[row, s.names.index(species_name(q))] -= x
            for q in prod:
                s.state[row, s.names.index(species_name(q))] += x
    run = s.run()
    ca = mt.conserved_amounts(run)
    drift = mt.drift(ca['values'])
    cons = {k: drift[k] for k in ca['conserved'] if k != 'TDP_total_minus_supply_plus_loss_uM'}
    out['conservation'] = dict(reactions=len(REACTIONS), steps=59, conserved_drift=cons, block_only_KPNB1_drift=drift['KPNB1_total_NCT_block_uM'], block_only_Ran_drift=drift['Ran_total_NCT_block_uM'],
                               TDP_block_total_drift=drift['TDP_total_NCT_block_uM'],
                               note='the block-only sums of KPNB1 and Ran move because ribosomal proteins borrow importin beta and pre-ribosome complexes hold two Ran each; the shared totals do not')
    ok = ok and max(cons.values()) < 1e-11 and drift['KPNB1_total_NCT_block_uM'] > 1e-2 and drift['Ran_total_NCT_block_uM'] > 1e-2 and drift['TDP_total_NCT_block_uM'] < 1e-11
    # (b) the shared pore, numbers chosen by hand; r = 0.5, half-load 10
    s = Synth(seed=8, r=.5, rows=3)
    for n in s.names:
        s.set(n, 0.)
    s.set('nuclear_intact_TDP_fraction', .5)
    for name, v in ((mt.nct('KPNB1_c'), 1.), (mt.nct('TDP_KPNA_KPNB1_n'), .25), (sc.COMPETITOR_NAMES[2], 2.), (sc.COMPETITOR_NAMES[3], 1.), ('nrt_NXF1_NXT1_cytoplasmic_uM', .2),
                    ('nrt_XPO1_nuclear_uM', .1), ('nrt_RNA_GA_NXF_nuclear_uM', .25), ('nrt_RNA_GB_NXF_cytoplasmic_uM', .5), ('nrt_protein_GA_KPNB1_cytoplasmic_uM', .5),
                    ('nrt_protein_GA_KPNB1_nuclear_uM', .25), ('nrt_pre40S_XPO1_RanGTP_cytoplasmic_uM', .1), ('nrt_pre60S_XPO1_RanGTP_nuclear_uM', .05),
                    (mt.nct('TDP_c'), 1.), (mt.nct('RanGTP_c'), .01), (mt.nct('RanGTP_n'), .1), (sc.COMPETITOR_NAMES[0], .3)):
        s.set(name, v)
    m = mt.transport_metrics(s.run())['values']
    own_hist = 1. + .25 / .5                                      # KPNB1_c + TDP complex in the nucleus / r
    own = own_hist + 2. + 1. / .5                                 # + competitor complex, cytoplasm and nucleus / r
    extra = (.2 + .1 / .5) + 1. * (.25 / .5 + .5) + (.5 + .25 / .5) + 10. * (.05 / .5 + .1)
    exp = dict(pore_occupancy_NCT_eight_carriers=own_hist / (10. + own_hist), pore_load_shared_uM=own + extra, pore_occupancy_shared=(own + extra) / (10. + own + extra),
               pore_gate_shared=1 / (1 + (own + extra) / 10.))
    out['shared_pore'] = {k: dict(expected_by_hand=v, computed=float(m[k][0]), error=abs(float(m[k][0]) - v)) for k, v in exp.items()}
    out['shared_pore']['hand_arithmetic'] = 'own carriers 1 + 0.25/0.5 = 1.5; competitor complex 2 + 1/0.5 = 4; export carriers 0.2 + 0.1/0.5 = 0.4; RNA 0.25/0.5 + 0.5 = 1; ribosomal proteins 0.5 + 0.25/0.5 = 1; pre-ribosomes 10 x (0.05/0.5 + 0.1) = 2; total 9.9'
    ok = ok and all(q['error'] < 1e-14 for q in out['shared_pore'].values() if isinstance(q, dict)) and abs(own + extra - 9.9) < 1e-14
    # (c) the competitor term of the RanGTP gradient: a state made stationary by construction
    def pools(s):
        s.state[:] = s.state[0]
        for n, v in ((mt.nct('KPNB1_c'), .5), (mt.nct('KPNA_KPNB1_c'), .5), (mt.nct('TDP_KPNA_KPNB1_c'), .5), (sc.COMPETITOR_NAMES[2], .3), (mt.nct('CAS_c'), .5),
                     (mt.nct('KPNA_c'), .5), ('nrt_protein_GA_KPNB1_cytoplasmic_uM', .5), (mt.nct('CAS_KPNA_RanGTP_c'), .001)):
            s.set(n, v)
    s = Synth(seed=8, rows=5)
    pools(s)
    p = s.config['nuclear_transport']
    C = .002
    get = lambda n: s.state[0, s.names.index(n)]
    removal = (p['RanGAP_s_inv'] + p['Ran_release_uM_inv_s'] * (get(mt.nct('KPNB1_c')) + get(mt.nct('KPNA_KPNB1_c')) + get(mt.nct('TDP_KPNA_KPNB1_c')) + get(sc.COMPETITOR_NAMES[2]))
               + p['CAS_assembly_uM_inv2_s'] * get(mt.nct('CAS_c')) * get(mt.nct('KPNA_c')) + s.config['RNA_export']['RP_Ran_release_uM_inv_s'] * get('nrt_protein_GA_KPNB1_cytoplasmic_uM'))
    N = C + (removal * C - p['dissociation_s_inv'] * get(mt.nct('CAS_KPNA_RanGTP_c'))) / p['passive_Ran_permeability_s_inv']
    s.set(mt.nct('RanGTP_c'), C)
    s.set(mt.nct('RanGTP_n'), N * p['nuclear_to_cytoplasmic_volume'])
    g = mt.rangtp_gradient_balance(s.run())
    term = float(g['terms_over_P']['competitor_complex_unloading'][0])
    without = float(g['gradient_stationary_formula'][0]) - term
    out['gradient_competitor_term'] = dict(stationary=g['stationary'], gradient_saved=float(g['gradient_saved'][0]), gradient_with_competitor_term=float(g['gradient_stationary_formula'][0]),
                                           gradient_by_the_old_formula_without_it=without, competitor_term=term, expected_term_by_hand=p['Ran_release_uM_inv_s'] * get(sc.COMPETITOR_NAMES[2]) / p['passive_Ran_permeability_s_inv'],
                                           relative_error_of_the_old_formula=without / float(g['gradient_saved'][0]) - 1)
    ok = ok and g['stationary']['status'] == 'assessed' and g['stationary']['max_relative_mismatch'] < 1e-12 and abs(term - out['gradient_competitor_term']['expected_term_by_hand']) < 1e-12 and abs(without / float(g['gradient_saved'][0]) - 1) > .01
    # (c2) a transient: cytoplasmic RanGTP decays; the nuclear value follows the full balance with the analytic derivative
    t = np.linspace(0., 20., 2001)
    s = Synth(seed=8, rows=len(t), t=t)
    pools(s)
    Ct = .002 * np.exp(-t / 5.)
    Nt = Ct + (-Ct / 5. + removal * Ct - p['dissociation_s_inv'] * get(mt.nct('CAS_KPNA_RanGTP_c'))) / p['passive_Ran_permeability_s_inv']
    s.set(mt.nct('RanGTP_c'), Ct)
    s.set(mt.nct('RanGTP_n'), Nt * p['nuclear_to_cytoplasmic_volume'])
    g = mt.rangtp_gradient_balance(s.run())
    mism = float(np.nanmax(np.abs(g['gradient_stationary_formula'] / g['gradient_saved'] - 1)))
    out['gradient_on_a_transient'] = dict(stationary=g['stationary'], integral_balance=g['integral_balance'], mismatch_of_the_stationary_formula_if_it_were_applied=mism)
    ok = ok and g['stationary']['status'] == 'not_applicable' and abs(g['integral_balance']['relative_residual']) < 1e-6 and mism > .05
    # (d) GTP budget with a transfer that changes over the window
    t = np.linspace(0., 100., 101)
    s = Synth('absent', seed=8, rows=len(t), t=t, export=False)
    geo = s.config['geometry']
    ratio = geo['soma_volume_um3'] / (np.pi * geo['process_radius_um'] ** 2 * geo['process_length_um'] * geo['process_accessible_fraction'])
    tau = s.config['local_translation_effective'][16]
    G, L = 400. - .02 * t, 390. - .32 * t                        # the difference grows from 10 to 40 uM
    flux = (G - L) / tau / ratio
    e, rho = .011, .0034
    cum_flux = np.r_[0., np.cumsum((flux[1:] + flux[:-1]) / 2 * np.diff(t))]
    s.set('translation_GTP_uM', G)
    s.set('local_translation_GTP_uM', L)
    s.set('elongation_GTP_hydrolyzed_uM', e * t)
    s.set(mt.nct('RCC1_forward'), rho * t)
    s.set(mt.nct('RCC1_reverse'), 0.)
    s.set('NDPK_reverse_uM', 0.)
    s.set('NDPK_forward_uM', (G - G[0]) + e * t + rho * t + cum_flux)
    b = mt.gtp_budget(s.run(), 0., 100.)
    with_end = b['NDPK_net'] - b['elongation'] - b['Ran_net_RCC1_exchange'] - b['local_transfer_end_value'] - b['dGTP_dt']
    out['budget_with_changing_transfer'] = dict(closure_with_window_mean=b['closure'], closure_if_the_end_flux_were_used=with_end, local_transfer_mean=b['local_transfer'],
                                                local_transfer_at_end=b['local_transfer_end_value'], dGTP_dt=b['dGTP_dt'], expected_error_of_the_end_flux=float((flux[0] - flux[-1]) / 2))
    ok = ok and abs(b['closure']) < 1e-12 and abs(with_end - (flux[0] - flux[-1]) / 2) < 1e-12 and abs(with_end) > 1e-4 and abs(b['dGTP_dt'] + .02) < 1e-15
    b0 = mt.gtp_budget(s.run(), 200., 300.)
    out['budget_window_outside_the_data'] = b0
    ok = ok and b0.get('status') == 'not_assessed'
    # (e) the mitochondrial branch and unknown resource blocks: no budget rather than a budget without their terms
    names = s.names + ['mito_synthetic_state']
    st = np.column_stack([s.state, np.ones(len(t))])
    blocks = [dict(name='synthetic', start=0, size=len(s.names)), dict(name='shared_mito21', start=len(s.names), size=1)]
    out['budget_with_mitochondrial_block'] = mt.gtp_budget(make_run(names, st, t, s.config, blocks=blocks), 0., 100.)
    blocks[1] = dict(name='unknown_%d' % len(s.names), start=len(s.names), size=1, supported=False)
    out['budget_with_unknown_block'] = mt.gtp_budget(make_run(names, st, t, s.config, blocks=blocks), 0., 100.)
    ok = ok and out['budget_with_mitochondrial_block'].get('status') == 'not_supported' and out['budget_with_unknown_block'].get('status') == 'not_supported'
    # (f) the inactive scalar permeability and the inherited competitor rates
    s = Synth(seed=8)
    s.config['nuclear_transport']['carrier_permeabilities_s_inv'] = [.4, .25, .2, .07, .3, .2, 1., .5]
    eff = mt.effective_parameters(s.run())
    out['effective_parameters'] = eff
    ok = ok and eff['scalar_facilitated_permeability_active'] is False and eff['competitor']['carrier_permeability_s_inv'][0] == .2 and 'inherited' in eff['competitor']['carrier_permeability_s_inv'][1] \
        and eff['competitor']['association_uM_inv_s'] == (.05, 'inherited from association_uM_inv_s')
    s.config['nuclear_transport']['competitor_carrier_permeability_s_inv'] = .9
    ok = ok and mt.effective_parameters(s.run())['competitor']['carrier_permeability_s_inv'] == (.9, 'explicit')
    return ok, out


# closure and elongation of the last 24 h of the 168-h preparations as computed before the window rule was introduced (test_results of 2026-11-28 14:22)
BUDGETS_BEFORE_A3 = dict(legacy_base=(-5.334505505106809e-15, 0.011446862042974463), nominal_redox=(-4.9315668499002544e-14, 0.01083628760759787),
                         effective_carbon=(-4.626292417001101e-15, 0.010719599449890956))


@check('8b', 'Closure of the somatic GTP budget on saved runs (base, Supply, carbon)', 'real')
def budget_real(ctx):
    out = {}
    ok = True
    for combo in ('legacy_base', 'nominal_redox', 'effective_carbon'):
        run = rn.series_run('prep_%s_h168' % combo)
        b = mt.gtp_budget(run, run.time_s[-1] - 86400., run.time_s[-1])
        out[combo] = {k: b[k] for k in ('window_s', 'points', 'elongation', 'Ran_net_RCC1_exchange', 'local_transfer', 'local_transfer_end_value', 'NDPK_net', 'dGTP_dt', 'closure',
                                         'basal_elongation_original', 'elongation_above_original_basal', 'elongation_above_GTP_corrected_basal')}
        out[combo]['closure_relative_to_elongation'] = b['closure'] / b['elongation']
        out[combo]['requested_window_s'], out[combo]['status'] = b['requested_window_s'], b['status']
        out[combo]['equal_to_the_values_before_the_window_rule'] = bool((b['closure'], b['elongation']) == BUDGETS_BEFORE_A3[combo])
        ok = ok and abs(b['closure'] / b['elongation']) < 1e-6 and out[combo]['equal_to_the_values_before_the_window_rule'] and b['requested_window_s'] == b['window_s']
        del run
        gc.collect()
    leg = out['legacy_base']
    out['legacy_two_bases'] = dict(above_original_basal_percent=100 * leg['elongation_above_original_basal']['relative'],
                                   above_GTP_corrected_basal_percent=100 * leg['elongation_above_GTP_corrected_basal']['relative'],
                                   expected='5.38 % over the original basal use and 6.53 % over the basal use times the GTP factor (reply to the review of Codex, 2026-11-28)')
    ok = ok and abs(out['legacy_two_bases']['above_original_basal_percent'] - 5.38) < .01 and abs(out['legacy_two_bases']['above_GTP_corrected_basal_percent'] - 6.53) < .01
    return ok, out


# ------------------------------------------------------------------------------------------------------------- check 9
@check(9, 'Time grids and optional windows', 'synthetic')
def time_windows(ctx):
    out = {}
    ok = True
    # short electrical-like grid: rounding to 1 ms merges distinct points, the declared rule keeps them
    t = np.r_[0., 1e-4 * 1.09 ** np.arange(60)]
    t = t[t <= .02]
    aud = cmp.rounding_audit(t)
    al, hist = cmp.align(t, t), cmp.align_historical(t, t)
    out['short_grid'] = dict(points=int(len(t)), rounding=aud, declared_common_rows=al['common_rows'], historical_common_rows=hist['common_rows'])
    ok = ok and aud['merged'] > 0 and al['common_rows'] == len(t) and hist['common_rows'] < len(t)
    # irregular, partly non-coincident grids: only exact common points, nothing interpolated
    ta, tb = np.array([0., .5, 1., 1.7, 2., 3.3, 4.]), np.array([0., 1., 1.5, 2., 3., 4.])
    al = cmp.align(ta, tb)
    out['non_coincident_grids'] = {k: v for k, v in al.items() if k not in ('ia', 'ib', 't')}
    out['non_coincident_grids']['common_times'] = al['t'].tolist()
    ok = ok and al['t'].tolist() == [0., 1., 2., 4.] and al['only_in_a'] == 3 and al['only_in_b'] == 2
    # repeated times
    ta, tb = np.array([0., 1., 1., 2.]), np.array([0., 1., 1., 2.])
    al = cmp.align(ta, tb)
    out['repeated_times_equal_multiplicity'] = dict(common_rows=al['common_rows'], pairs=list(zip(al['ia'].tolist(), al['ib'].tolist())))
    ok = ok and al['common_rows'] == 4
    out['repeated_times_different_multiplicity'] = refusal(lambda: cmp.align(ta, np.array([0., 1., 2.])), 'different number of times')
    al = cmp.align(ta, np.array([0., 1., 2.]), repeated='last')
    out['repeated_times_last_occurrence_when_chosen_explicitly'] = list(zip(al['ia'].tolist(), al['ib'].tolist()))
    ok = ok and out['repeated_times_last_occurrence_when_chosen_explicitly'] == [(0, 0), (2, 1), (3, 2)]
    # tolerance
    ta, tb = np.array([0., 1., 2., 3.]), np.array([0., 1. + 1e-12, 2. - 1e-12, 3.])
    out['float_noise_exact_rule'] = cmp.align(ta, tb)['common_rows']
    out['float_noise_declared_tolerance_1e-9'] = cmp.align(ta, tb, tolerance_s=1e-9)['common_rows']
    out['tolerance_not_below_half_spacing'] = refusal(lambda: cmp.align(ta, tb, tolerance_s=.5), 'ambiguous alignment')
    ok = ok and out['float_noise_exact_rule'] == 2 and out['float_noise_declared_tolerance_1e-9'] == 4
    out['decreasing_time'] = refusal(lambda: cmp.align(np.array([0., 2., 1.]), ta), 'decreases')
    # windows
    th = np.linspace(0., .5, 200)
    y = 1 + .001 * th
    out['window_outside_the_data'] = cmp.window_stats(th, y, 24., 96.)
    out['window_with_too_few_points'] = cmp.window_stats(np.array([0., 50., 100.]), np.array([1., 1., 1.]), 0., 100.)
    out['window_inside_the_data'] = cmp.window_stats(th, y, 0., .5)
    st = cmp.stationarity(th, dict(flat=y), .5, 72., .01, .001)
    out['stationarity_of_a_short_file'] = st['flat']
    ok = ok and out['window_outside_the_data']['status'] == 'not_assessed' and out['window_with_too_few_points']['status'] == 'not_assessed' \
        and out['window_inside_the_data']['status'] == 'assessed' and st['flat']['status'] == 'not_assessed'
    # strict pair of two short synthetic runs: the long windows are not assessed and the pair is not a pass for them
    t = np.linspace(0., .2, 30)
    a, b = Synth(seed=9, rows=30, t=t), Synth(seed=9, rows=30, t=t)
    b.state[1:] *= 1 + 1e-9
    p = cmp.strict_pair(a.run(), b.run())
    out['short_strict_pair'] = dict(scaled_status=p['scaled_status'], max_scaled=p['max_scaled'], after_24h=p['max_scaled_after_24h'], at_72h=p['max_scaled_at_72h'])
    ok = ok and p['scaled_status'] == 'passed' and p['max_scaled_after_24h']['status'] == 'not_assessed' and p['max_scaled_at_72h']['status'] == 'not_assessed'
    # no common time points at all
    c_ = Synth(seed=9, rows=30, t=np.r_[0., np.linspace(.0031, .19, 29)])
    c_.state[0] = a.state[0]
    p = cmp.strict_pair(a.run(), c_.run())
    out['pair_with_one_common_point'] = dict(common_rows=p.get('common_rows'), status=p['status'], scaled_status=p['scaled_status'], reason=p.get('reason'), only_in_a=p['alignment']['only_in_a'], only_in_b=p['alignment']['only_in_b'])
    ok = ok and p['alignment']['only_in_a'] == 29 and p['common_rows'] == 1 and p['status'] == 'not_assessed' and p['scaled_status'] == 'not_assessed'
    d_ = Synth(seed=9, rows=30, t=np.r_[np.linspace(0., .1, 20), np.linspace(.105, .19, 10)])
    d_.state[0] = a.state[0]
    e_ = Synth(seed=9, rows=20, t=np.linspace(0., .1, 20))
    e_.state[0] = a.state[0]
    p = cmp.strict_pair(d_.run(), e_.run())
    out['pair_whose_common_grid_stops_early'] = dict(common_rows=p.get('common_rows'), status=p['status'], reason=p.get('reason'))
    ok = ok and p['status'] == 'not_assessed' and p['common_rows'] == 20
    return ok, out


# ------------------------------------------------------------------------------------------------------------ check 10
PROPOSAL = {sc.COMPETITOR_NAMES[0]: mt.nct('TDP_c'), sc.COMPETITOR_NAMES[1]: mt.nct('TDP_n'), sc.COMPETITOR_NAMES[2]: mt.nct('TDP_KPNA_KPNB1_c'), sc.COMPETITOR_NAMES[3]: mt.nct('TDP_KPNA_KPNB1_n')}


@check(10, 'Transfer of absolute tolerances by name', 'real + synthetic')
def tolerances(ctx):
    import hashlib
    out = {}
    ok = True
    for kind, new_run in (('base', 'live_on'), ('redox', 'live_on_redox'), ('carbon', 'live_on_carbon')):
        src = rn.read_json(rn.SERIES / ('atol_Burley_%s.json' % kind))
        vec = src['atol']
        assert hashlib.sha256(np.array(vec).tobytes()).hexdigest() == src['sha256'], 'tolerance file does not match its own hash'
        done = rn.read_json(rn.RUNS / ('prep_legacy_%s_h24_done.json' % kind))
        assert done['identity']['atol'] == src['sha256'], 'the jobs of the series did not use this vector'
        old = rn.series_table(kind, rn.read_json(rn.RUNS / ('prep_legacy_%s_h24_checkpoint.json' % kind))['state_schema'])
        new = rn.codex_run(new_run).table
        tr = cmp.transfer_atol(old, vec, new, proposal=PROPOSAL)
        exact = all(tr['atol'][new.index(n)] == v for n, v in zip(old.analysis, vec))
        naive = vec + [None] * (len(new) - len(vec))                      # the forbidden shortcut: the old vector as the first numbers of the new one
        wrong = [i for i, n in enumerate(new.analysis) if naive[i] is not None and naive[i] != tr['atol'][i] and tr['atol'][i] is not None]
        wrong += [i for i, n in enumerate(new.analysis) if tr['atol'][i] is None and naive[i] is not None]
        full = cmp.apply_proposal(tr)
        out[kind] = dict(source=dict(file='atol_Burley_%s.json' % kind, sha256=src['sha256'], states=len(vec), schema=old.physical_sha256),
                         target=dict(run=new_run, states=len(new), schema=new.physical_sha256), carried=tr['carried'], carried_exactly=exact, moved_to_another_index=tr['moved_to_another_index'],
                         uncovered=tr['uncovered'], dropped_from_old=tr['dropped_from_old'], proposal=tr['proposal'],
                         positional_shortcut_would_mislabel_states=len(wrong), first_mislabelled=[new.analysis[i] for i in wrong[:4]],
                         vector_after_explicit_proposal=dict(states=len(full), none_left=sum(v is None for v in full)))
        ok = ok and exact and tr['carried'] == len(vec) and tr['uncovered'] == list(sc.COMPETITOR_NAMES) and not tr['dropped_from_old'] and len(wrong) > 0 and not any(v is None for v in full)
    # synthetic: an unknown field stays uncovered and is never filled silently
    a, b = Synth('absent', seed=10), Synth('positive', seed=10, mid=('new_state_without_tolerance',))
    tr = cmp.transfer_atol(a.run().table, [1e-9 * (i + 1) for i in range(len(a.names))], b.run().table, proposal=PROPOSAL)
    out['synthetic_unknown_field'] = dict(uncovered=tr['uncovered'], still_uncovered_after_proposal=tr['proposal']['still_uncovered'],
                                          apply_refused=refusal(lambda: cmp.apply_proposal(tr), 'uncovered tolerances remain'))
    out['without_proposal_refused'] = refusal(lambda: cmp.apply_proposal(cmp.transfer_atol(a.run().table, [1e-9] * len(a.names), b.run().table)), 'uncovered tolerances remain')
    out['vector_of_wrong_length'] = refusal(lambda: cmp.transfer_atol(a.run().table, [1e-9] * 3, b.run().table), 'tolerance vector has')
    ok = ok and tr['proposal']['still_uncovered'] == ['new_state_without_tolerance'] and len(tr['uncovered']) == 5
    out['note'] = 'the proposal for the four competitor states is a proposal: tolerances and the grid of the future series need a separate protocol decision; nothing was run with these vectors'
    return ok, out


# ------------------------------------------------------------------------------------------------------------ check 11
@check(11, 'The reader starts nothing and writes nothing', 'real')
def hygiene(ctx):
    model = [m for m in READER_MODULES if any(w in m.lower() for w in ('neuron', 'nrn', 'numba', 'scipy', 'model_api', 'transport_codex', 'integrated_neuron', 'llvmlite'))]
    out = dict(modules_loaded_by_the_four_reader_modules=len(READER_MODULES), model_or_solver_modules_among_them=model,
               environment_note='als_neuron_bootstrap_codex is loaded by a .pth file of the interpreter before any script runs; it sets paths and does not import NEURON',
               archival_reader_note='check 1 imports the archival observe.py of the series for the regression; that import loads numba through the snapshot transport module and is not part of the new reader')
    return not model, out


@check(12, 'Metadata a future job must save (saved pieces of an old run stand in for the result of a model call)', 'real')
def metadata_export(ctx):
    tag = 'prep_legacy_base_h24'
    ref = rn.series_run(tag)
    cp = rn.read_json(rn.RUNS / (tag + '_checkpoint.json'))
    z = dict(state_schema=cp['state_schema'], columns=rn.read_json(rn.RUNS / 'columns_base.json'), config=rn.read_json(rn.RUNS / 'config_legacy_base.json'),
             checkpoint=cp, time_s=ref.time_s, state=ref.state, integrated_columns=tuple(ref.table.analysis))
    kw = dict(sources=ref.passport['sources'], transport_supports=SUPPORTS, forcing=ref.passport['forcing'], host_source_path=rn.SNAP_HOST)
    traj = dict(kind='array')
    p, tb = rn.export_metadata(z, rn.SNAP_LAYOUT, rn.SNAP_API, traj, **kw)
    out = dict(stand_in=tag, note='no model was called: the dictionary is assembled from the saved columns, schema, configuration, checkpoint and trajectory of an old run',
               names_equal_to_the_reader=bool(tb.analysis == ref.table.analysis and tb.physical == ref.table.physical), fingerprint=p['config_fingerprint'],
               integrated_columns_checked=tb.origin.get('integrated_columns_checked'), route=tb.origin['route'],
               array_hash_recorded=bool(p['trajectory']['array_sha256'] == sc.payload_sha256(ref.time_s, ref.state)),
               fingerprint_check=p['fingerprint_check']['status'], limitations=p['limitations'])
    wrong = list(ref.table.analysis)
    wrong[3400], wrong[3401] = wrong[3401], wrong[3400]
    out['wrong_integrated_columns'] = refusal(lambda: rn.export_metadata(dict(z, integrated_columns=wrong), rn.SNAP_LAYOUT, rn.SNAP_API, traj, **kw), 'integrated_columns')
    for k in ('state_schema', 'columns', 'config', 'checkpoint'):
        out['result_without_' + k] = refusal(lambda k=k: rn.export_metadata({a: b for a, b in z.items() if a != k}, rn.SNAP_LAYOUT, rn.SNAP_API, traj, **kw), 'must not be saved')
    out['payload_of_another_array'] = refusal(lambda: rn.export_metadata(z, rn.SNAP_LAYOUT, rn.SNAP_API, dict(kind='array', sha256='0' * 64), **kw), 'payload')
    # an unknown block appended to the saved columns: route A still confirms the schema and marks the block unsupported
    cols = z['columns'] + ['future_block_state_%d' % i for i in range(3)]
    phys = ref.table.physical + ['future_block_state_%d' % i for i in range(3)]
    schema = dict(version=cp['state_schema']['version'], sha256=sc.names_hash(phys), count=len(phys))
    t2 = sc.table_from_saved(schema, cols, rn.SNAP_LAYOUT, rn.SNAP_API)
    st = np.column_stack([ref.state, np.ones((len(ref.time_s), 3))])
    run = mt.Run(sc.build_passport('synthetic', t2, schema, z['config'], dict(kind='array', synthetic=True), ref.time_s, transport_supports=SUPPORTS), t2, ref.time_s, st)
    notes = sc.validate(run.passport, t2, ref.time_s, st)
    same_metrics = same(mt.transport_metrics(run)['values'], mt.transport_metrics(ref)['values'])
    out['unknown_appended_block'] = dict(blocks=[b['name'] for b in t2.blocks][-2:], unsupported=[b['name'] for b in t2.unsupported_blocks()], validation_notes=notes,
                                         transport_metrics_unchanged=same_metrics, GTP_budget=mt.gtp_budget(run, 0., 86400.).get('status'),
                                         note='real saved names plus three synthetic names; shows the limit of support for blocks this package does not know')
    ok = out['names_equal_to_the_reader'] and out['array_hash_recorded'] and out['integrated_columns_checked'] is True and same_metrics and out['fingerprint_check'] == 'verified' and out['limitations'] == [] and out['unknown_appended_block']['GTP_budget'] == 'not_supported' \
        and len(t2.unsupported_blocks()) == 1
    return ok, out


@check(13, 'The nine short pairs of the old series (0-120 s)', 'real')
def short_pairs(ctx):
    out = {}
    ok = True
    for combo in rn.COMBOS:
        pair = rn.series_short(combo)
        done = rn.read_json(rn.RUNS / ('short_%s_done.json' % combo))
        p = cmp.strict_pair(pair['ordinary'], pair['strict'], mode='declared')
        row = dict(states=int(pair['ordinary'].state.shape[1]), rows=p['rows_a'], common_rows=p['common_rows'], max_scaled=p['max_scaled'], saved_max_scaled=done['max_scaled'],
                   scaled_status=p['scaled_status'], saved_passed=done['passed'], worst=p['max_scaled_at']['saved_name'], saved_worst=done['max_scaled_at']['column'],
                   after_24h=p['max_scaled_after_24h'], notes=p['notes'], selected_status=p['selected_status'], selected_reason=p.get('selected_reason'))
        ok = ok and p['max_scaled'] == done['max_scaled'] and (p['scaled_status'] == 'passed') == done['passed'] and row['worst'] == row['saved_worst'] and isinstance(row['after_24h'], dict)
        out[combo] = row
    return ok, out


@check(14, 'Load minus its own control on saved branches', 'real')
def load_minus_control(ctx):
    saved = rn.read_json(rn.SERIES / 'load_analysis.json')['combinations']
    out = {}
    ok = True
    for combo in ('legacy_base', 'effective_carbon'):
        load, control = rn.series_run('load_%s_repeated' % combo), rn.series_run('load_%s_control' % combo)
        sv = saved[combo]['vs_control__repeated']
        names = [mt.HISTORICAL_NAMES.get(n, n) for n in sv['observables']]
        pd = cmp.paired_difference(load, control, names, mode='historical')
        bad, compared = [], 0
        for old in sv['observables']:
            d = pd['difference'][mt.HISTORICAL_NAMES.get(old, old)]
            m = int(np.argmax(np.abs(d)))
            got = (float(d[m]), float(pd['time_h'][m]), float(d[-1]))
            want = (sv['observables'][old]['max_difference'], sv['observables'][old]['at_h'], sv['observables'][old]['at_72h'])
            compared += 3
            if got != want:
                bad.append(dict(observable=old, got=got, saved=want))
        dec = cmp.paired_difference(load, control, ['nuclear_TDP_fraction'], mode='declared')
        ctx.setdefault('load_control_setup', {})[combo] = pd['physical_setup']
        out[combo] = dict(observables=len(names), values_compared=compared, differing=bad, common_rows=pd['alignment']['common_rows'], saved_common_rows=sv['common_rows'],
                          physical_setup=pd['physical_setup'],
                          declared_rule=dict(common_rows=dec['alignment']['common_rows'], only_in_load=dec['alignment']['only_in_a'], only_in_control=dec['alignment']['only_in_b']),
                          rows=[int(len(load.time_s)), int(len(control.time_s))])
        ok = ok and not bad and pd['alignment']['common_rows'] == sv['common_rows']
        del load, control
        gc.collect()
    return ok, out


def setup_refusal(fn, *needles):
    return refusal(fn, *needles)


@check(15, 'Review A1: the whole physical setup is compared before any difference is taken', 'real + synthetic')
def physical_setup(ctx):
    out = dict(refused={}, accepted={})
    R, A = out['refused'], out['accepted']
    base = Synth(rows=12, seed=101)

    def run(config=None, supports=SUPPORTS, forcing=FORCING, complete=True, fingerprint=None, state=None, t=None, label='synthetic'):
        r = make_run(base.names, base.state if state is None else state, base.t if t is None else t, json.loads(json.dumps(base.config if config is None else config)),
                     label=label, supports=supports, forcing=forcing, complete=complete, fingerprint=fingerprint)
        return r
    a = run(label='a')
    # --- strict pairs
    R['strict: transport supports 1 against 0.5'] = refusal(lambda: cmp.strict_pair(a, run(supports=dict(values=dict(SUPPORTS['values'], RanGAP_RanBP=.5), source='synthetic'))), 'transport supports differ')
    b = run(label='b')
    b.passport['resources'] = dict(branch='base', oxidant=dict(H2O2_uM=10.))
    R['strict: resource metadata differ'] = refusal(lambda: cmp.strict_pair(a, b), 'resource branch or resource parameters differ')
    R['strict: activity schedule differs'] = refusal(lambda: cmp.strict_pair(a, run(forcing=dict(FORCING, activity=dict(branch='repeated', source='synthetic')))), 'external schedule differs: activity')
    R['strict: oxidant schedule differs'] = refusal(lambda: cmp.strict_pair(a, run(forcing=dict(FORCING, oxidant=dict(factor=3., source='synthetic')))), 'external schedule differs: oxidant')
    cfg = json.loads(json.dumps(base.config))
    cfg['local_translation_effective'][16] *= 2.
    R['strict: no fingerprint, local GTP exchange time doubled (a field outside the four sections compared before)'] = refusal(lambda: cmp.strict_pair(a, run(config=cfg)), 'parameters differ: local_translation_effective[16]')
    cfg = json.loads(json.dumps(base.config))
    cfg['geometry']['soma_volume_um3'] *= 1.01
    R['strict: geometry differs'] = refusal(lambda: cmp.strict_pair(a, run(config=cfg)), 'parameters differ: geometry.soma_volume_um3')
    b = run(label='b')
    b.config['translation_substrates']['GTP0_uM'] = 401.
    R['strict: configuration changed after the passport was issued'] = refusal(lambda: cmp.strict_pair(a, b), 'changed after its passport was issued')
    R['strict: equal configurations but different fingerprints'] = refusal(lambda: cmp.strict_pair(run(fingerprint='f' * 64), run(fingerprint='e' * 64)), 'fingerprints differ')
    R['strict: no fingerprints and incomplete saved configurations'] = refusal(lambda: cmp.strict_pair(run(complete=False), run(complete=False)), 'cannot be confirmed')
    R['strict: external schedules not recorded'] = refusal(lambda: cmp.strict_pair(run(forcing=None), run(forcing=None)), 'cannot be confirmed')
    R['strict: supports not recorded'] = refusal(lambda: cmp.strict_pair(run(supports=None), run(supports=None)), 'cannot be confirmed')
    b = run(label='b')
    b.passport['sources'] = dict(snapshot='another version')
    R['strict: source versions differ'] = refusal(lambda: cmp.strict_pair(a, b), 'source versions differ')
    x, y = rn.series_run('prep_legacy_base_h24'), rn.series_run('prep_nominal_base_h24')
    R['strict, real: two transport variants of the series'] = refusal(lambda: cmp.strict_pair(x, y), 'parameters differ: nuclear_transport')
    R['strict: a load field declared for a strict pair'] = refusal(lambda: cmp.compatibility(a, a, 'strict_pair', load_fields=('activity',)), 'not allowed here')
    # --- load against its own control
    cfg = json.loads(json.dumps(base.config))
    cfg['nuclear_transport']['RanGAP_s_inv'] *= 2.
    R['load / control: RanGAP doubled and different fingerprints, same start state'] = refusal(
        lambda: cmp.paired_difference(run(fingerprint='synthetic_config_A'), run(config=cfg, fingerprint='synthetic_config_B'), ['nuclear_TDP_fraction']), 'parameters differ: nuclear_transport.RanGAP_s_inv')
    load = run(forcing=dict(FORCING, activity=dict(branch='repeated', source='synthetic')))
    R['load / control: oxidant differs but only the activity is declared'] = refusal(
        lambda: cmp.paired_difference(run(forcing=dict(activity=dict(branch='repeated', source='synthetic'), oxidant=dict(factor=3., source='synthetic'))), a, ['nuclear_TDP_fraction']), 'external schedule differs: oxidant')
    R['load / control: supports differ, not declared'] = refusal(
        lambda: cmp.paired_difference(run(supports=dict(values=dict(SUPPORTS['values'], import_binding=0.), source='synthetic')), a, ['nuclear_TDP_fraction']), 'transport supports differ')
    R['load / control: unknown load field'] = refusal(lambda: cmp.paired_difference(load, a, ['nuclear_TDP_fraction'], load_fields=('parameters',)), 'not allowed here')
    ox3, rep_ = rn.series_run('load_legacy_redox_repeated_ox3'), rn.series_run('load_legacy_redox_repeated')
    R['load / control, real: H2O2 x3 branch against x1 with only the activity declared'] = refusal(lambda: cmp.paired_difference(ox3, rep_, ['nuclear_TDP_fraction'], mode='historical'), 'external schedule differs: oxidant')
    pd = cmp.paired_difference(ox3, rep_, ['nuclear_TDP_fraction'], mode='historical', load_fields=('oxidant',))
    A['load / control, real: H2O2 x3 against x1 with the oxidant declared'] = dict(observed=pd['physical_setup']['observed_load_differences'], fingerprints=pd['physical_setup']['fingerprints'],
                                                                                   common_rows=pd['alignment']['common_rows'])
    ok = pd['physical_setup']['observed_load_differences'] == ['oxidant'] and pd['physical_setup']['fingerprints'] == 'both present, equal'
    del ox3, rep_
    gc.collect()
    pd = cmp.paired_difference(load, a, ['nuclear_TDP_fraction'])
    A['load / control: only the declared activity schedule differs'] = dict(observed=pd['physical_setup']['observed_load_differences'], notes=pd['notes'])
    ok = ok and pd['physical_setup']['observed_load_differences'] == ['activity']
    pd = cmp.paired_difference(run(supports=dict(values=dict(SUPPORTS['values'], import_binding=0.), source='synthetic')), a, ['nuclear_TDP_fraction'], load_fields=('transport_supports',))
    A['load / control: supports declared as the load (import block)'] = dict(observed=pd['physical_setup']['observed_load_differences'])
    ok = ok and pd['physical_setup']['observed_load_differences'] == ['transport_supports']
    A['load / control, real: repeated branch against its control'] = ctx.get('load_control_setup', 'see check 14 (not run in this call)')
    # --- stage joints
    t2 = base.t + base.t[-1]
    st2 = base.state.copy()
    st2[0] = base.state[-1]
    cfg = json.loads(json.dumps(base.config))
    cfg['nuclear_transport']['RanGAP_s_inv'] *= 2.
    R['stage joint: RanGAP doubled, no fingerprints, times and boundary state made to agree'] = refusal(lambda: cmp.chain([a, run(config=cfg, state=st2, t=t2, label='second')]), 'parameters differ: nuclear_transport.RanGAP_s_inv')
    R['stage joint: no fingerprints and incomplete configurations'] = refusal(lambda: cmp.chain([run(complete=False, label='first'), run(complete=False, state=st2, t=t2, label='second')]), 'cannot be confirmed')
    ch = cmp.chain([run(complete=False, label='first'), run(complete=False, state=st2, t=t2, label='second')], archival=True)
    A['stage joint, archival mode: the same incomplete passports'] = dict(rows=int(len(ch.time_s)), limitations=ch.passport['limitations'])
    ok = ok and len(ch.passport['limitations']) == 1 and 'identity of the configuration' in ch.passport['limitations'][0]
    ch = cmp.chain([a, run(state=st2, t=t2, label='second')])
    A['stage joint: complete equal configurations'] = dict(rows=int(len(ch.time_s)), joints=ch.passport['joints'], limitations=ch.passport['limitations'])
    ok = ok and len(ch.time_s) == 23 and ch.passport['limitations'] == []
    h24, h72, h168 = x, rn.series_run('prep_legacy_base_h72'), rn.series_run('prep_legacy_base_h168')
    ch = cmp.chain([h24, h72, h168])
    A['stage joint, real: preparation 24 h + 72 h + 168 h'] = dict(rows=int(len(ch.time_s)), joints=ch.passport['joints'])
    ok = ok and all(j['checkpoint_link'] == 'confirmed' and j['fingerprints'] == 'both present, equal' for j in ch.passport['joints'])
    R['stage joint, real: 168 h directly after 24 h'] = refusal(lambda: cmp.chain([h24, h168]), 'did not start from the checkpoint')
    R['stage joint, real: a stage of another transport variant'] = refusal(lambda: cmp.chain([h24, rn.series_run('prep_nominal_base_h72')]), 'parameters differ')
    # --- one setup, different solver settings
    u, v = run(label='coarse'), run(label='fine')
    u.passport['solver'], v.passport['solver'] = dict(rtol=1e-7, max_step_s=300.), dict(rtol=3e-8, max_step_s=150.)
    q = cmp.strict_pair(u, v)
    A['strict: one setup, different solver settings'] = dict(status=q['status'], solver_settings_differ=q['physical_setup']['solver_settings_differ'], notes=q['notes'])
    ok = ok and q['status'] == 'passed' and q['physical_setup']['solver_settings_differ'] is True
    q = cmp.strict_pair(rn.codex_run('live_on'), rn.codex_run('live_on_strict'))
    A['strict, real: short pair of Codex'] = dict(scaled_status=q['scaled_status'], max_scaled=q['max_scaled'], physical_setup=q['physical_setup'])
    ok = ok and q['scaled_status'] == 'passed' and q['physical_setup']['fingerprints'] == 'both present, equal' and q['physical_setup']['solver_settings_differ'] is True
    q = cmp.strict_pair(run(complete=False), run(complete=False), archival=True)
    A['strict, archival mode: incomplete passports'] = dict(status=q['status'], notes=q['notes'], unconfirmed=q['physical_setup']['unconfirmed'])
    ok = ok and any(n.startswith('ARCHIVAL') for n in q['notes'])
    out['counts'] = dict(refused=len(R), accepted=len(A))
    out['note'] = 'no criterion of numerical convergence was added or changed; the archival mode never excuses a difference, it only turns missing evidence into a stated limitation'
    return ok, out


@check(16, 'Review A2: the export of a passport checks the checkpoint and the configuration', 'real')
def export_checkpoint(ctx):
    tag = 'prep_legacy_base_h24'
    ref = rn.series_run(tag)
    cp = rn.read_json(rn.RUNS / (tag + '_checkpoint.json'))
    cfg = rn.read_json(rn.RUNS / 'config_legacy_base.json')
    z = dict(state_schema=cp['state_schema'], columns=rn.read_json(rn.RUNS / 'columns_base.json'), config=cfg, checkpoint=cp, time_s=ref.time_s, state=ref.state,
             integrated_columns=tuple(ref.table.analysis))
    full = dict(sources=ref.passport['sources'], transport_supports=ref.passport['transport_supports'], forcing=ref.passport['forcing'], host_source_path=rn.SNAP_HOST)
    old_style = dict(sources=ref.passport['sources'], transport_supports=ref.passport['transport_supports'])
    ex = lambda zz, kw=full: rn.export_metadata(zz, rn.SNAP_LAYOUT, rn.SNAP_API, dict(kind='array'), **kw)[0]
    out = dict(refused={}, accepted={}, stand_in=tag, note='no model was called: saved columns, schema, configuration, checkpoint and trajectory of an old run stand in for a result')
    R, A = out['refused'], out['accepted']
    p = ex(z)
    A['the real saved set'] = dict(fingerprint_check=p['fingerprint_check'], limitations=p['limitations'], checkpoint=p['checkpoint'], config_fingerprint=p['config_fingerprint'])
    ok = p['fingerprint_check']['status'] == 'verified' and p['limitations'] == [] and p['checkpoint']['digest'] == ref.passport['checkpoint']['digest']
    p = ex(z, old_style)
    A['the real saved set without the host source and without the schedules'] = dict(fingerprint_check=p['fingerprint_check'], limitations=p['limitations'])
    ok = ok and p['fingerprint_check']['status'] == 'not_verified' and len(p['limitations']) == 2 and p['fingerprint_scope'] is None
    p = ex(z, dict(full, host_source_path=rn.SNAP_API))
    A['a host source without the reviewed fingerprint statement'] = dict(fingerprint_check=p['fingerprint_check'], limitations=p['limitations'])
    ok = ok and p['fingerprint_check']['status'] == 'not_verified' and len(p['limitations']) == 1
    change = lambda **kw: dict(z, checkpoint=dict(cp, **kw))
    R['empty checkpoint'] = refusal(lambda: ex(dict(z, checkpoint={})), 'cannot identify the run')
    R['empty checkpoint, call without host source (the call of the review)'] = refusal(lambda: ex(dict(z, checkpoint={}), old_style), 'cannot identify the run')
    R['checkpoint without fingerprint'] = refusal(lambda: ex(change(fingerprint=None)), 'cannot identify the run')
    R['checkpoint with an empty fingerprint'] = refusal(lambda: ex(change(fingerprint='')), 'no fingerprint')
    R['checkpoint of another schema'] = refusal(lambda: ex(change(state_schema=dict(cp['state_schema'], sha256='0' * 64))), 'another state schema')
    R['checkpoint at another time'] = refusal(lambda: ex(change(time_s=cp['time_s'] - 600.)), 'the trajectory ends at')
    moved = list(cp['state'])
    moved[5] += 1e-9
    R['checkpoint with another end state'] = refusal(lambda: ex(change(state=moved)), 'not the last row')
    R['checkpoint with a baseline of another length'] = refusal(lambda: ex(change(baseline_state=cp['baseline_state'][:-1])), 'baseline state')
    foreign = dict(cp, state_schema=dict(version='wrong', count=1, sha256='0' * 64), time_s=-123., state=[123.], fingerprint='wrong_fingerprint')
    R['foreign checkpoint of the review (other schema, -123 s, one state)'] = refusal(lambda: ex(dict(z, checkpoint=foreign), old_style), 'another state schema')
    later = rn.read_json(rn.RUNS / 'prep_legacy_base_h72_checkpoint.json')
    R['checkpoint of the next stage of the same run (same schema and fingerprint)'] = refusal(lambda: ex(dict(z, checkpoint=later)), 'the trajectory ends at')
    R['configuration of another transport variant'] = refusal(lambda: ex(dict(z, config=rn.read_json(rn.RUNS / 'config_nominal_base.json'))), 'does not hash to the fingerprint')
    one = json.loads(json.dumps(cfg))
    one['nuclear_transport']['RanGAP_s_inv'] *= 2.
    R['configuration with one changed parameter'] = refusal(lambda: ex(dict(z, config=one)), 'does not hash to the fingerprint')
    R['checkpoint whose fingerprint was replaced'] = refusal(lambda: ex(change(fingerprint='f' * 64)), 'does not hash to the fingerprint')
    R['no source version'] = refusal(lambda: ex(z, dict(full, sources={})), 'source version')
    R['no transport supports'] = refusal(lambda: ex(z, dict(full, transport_supports=None)), 'transport supports')
    p = ex(dict(z, config=one), old_style)
    out['boundary_without_the_contract'] = dict(
        case='one changed parameter, exported without the host source', accepted=True, fingerprint_check=p['fingerprint_check'], limitations=p['limitations'],
        note='without the contract of the run version a foreign configuration cannot be recognised; the passport then says the link is not verified and carries its own digest, '
             'which differs from the fingerprint: %s vs %s' % (p['config_sha256_sorted_json'][:16], p['config_fingerprint'][:16]))
    ok = ok and p['fingerprint_check']['status'] == 'not_verified' and p['config_sha256_sorted_json'] != p['config_fingerprint'] and len(p['limitations']) == 2
    out['counts'] = dict(refused=len(R), accepted=len(A))
    return ok, out


@check(17, 'Review A3: the GTP budget is reported only for a requested window that the data cover', 'real + synthetic')
def budget_window(ctx):
    out = {}
    live = rn.codex_run('live_on')
    b = mt.gtp_budget(live, 0., 72 * 3600.)
    out['real 0.2 s trace, 72 h requested'] = b
    ok = b['status'] == 'not_assessed' and 'closure' not in b and b['requested_window_s'] == [0., 259200.] and b['data_window_s'] == [0., .2]
    b = mt.gtp_budget(live, 0., 72 * 3600., diagnostic_partial=True)
    out['the same with the explicit partial diagnosis'] = dict(status=b['status'], reason=b['reason'], top_level_closure='closure' in b,
                                                               partial_diagnostic={k: b['partial_diagnostic'][k] for k in ('diagnostic_note', 'covered_fraction_of_request', 'actual_window_s', 'closure')})
    ok = ok and b['status'] == 'not_assessed' and 'closure' not in b and abs(b['partial_diagnostic']['closure']) < 1e-9 and b['partial_diagnostic']['covered_fraction_of_request'] < 1e-6
    b = mt.gtp_budget(live, 0., .2)
    out['the same trace, its own window 0..0.2 s'] = {k: b[k] for k in ('status', 'requested_window_s', 'window_s', 'points', 'closure')}
    ok = ok and b['status'] == 'assessed' and b['window_s'] == [0., .2] and b['points'] == 157
    run = rn.series_run('prep_legacy_base_h168')
    t = run.time_s
    for label, lo, hi, needle in (('left bound before the data', 0., t[-1], 'not covered'), ('right bound after the data', t[-1] - 86400., t[-1] + 600., 'not covered'),
                                  ('both bounds inside the data, between saved points', t[-1] - 86400. + 1., t[-1] - 1., 'not on the saved grid'),
                                  ('only the left bound between saved points', t[-1] - 86400. + 1., t[-1], 'not on the saved grid'), ('reversed window', t[-1], t[-1] - 86400., 'empty or reversed')):
        b = mt.gtp_budget(run, lo, hi)
        out['real 168-h preparation: ' + label] = dict(status=b['status'], reason=b['reason'], has_closure='closure' in b)
        ok = ok and b['status'] == 'not_assessed' and 'closure' not in b and needle in b['reason']
    b = mt.gtp_budget(run, t[-1] - 86400., t[-1])
    out['real 168-h preparation: fully covered window on the grid'] = {k: b[k] for k in ('status', 'requested_window_s', 'window_s', 'points', 'closure', 'elongation')}
    ok = ok and b['status'] == 'assessed' and (b['closure'], b['elongation']) == BUDGETS_BEFORE_A3['legacy_base'] and b['requested_window_s'] == b['window_s']
    b = mt.gtp_budget(run, t[-1] - 86400. + 1e-7, t[-1], tolerance_s=1e-6)
    out['explicit tolerance 1e-6 s for a bound 1e-7 s off the grid'] = {k: b[k] for k in ('status', 'requested_window_s', 'window_s', 'closure')}
    ok = ok and b['status'] == 'assessed' and b['closure'] == BUDGETS_BEFORE_A3['legacy_base'][0]
    out['rule'] = mt.BUDGET_WINDOW_RULE
    return ok, out


# ---------------------------------------------------------------------------------------------------------------- driver
def folder_state(path, readme=False):
    """Names, sizes and modification times of the files of a folder.  README.md is watched separately: any session may rewrite it with the navigation tool."""
    if not Path(path).exists(): return None  # absent historical inputs stay absent
    return sorted((p.name, p.stat().st_size, p.stat().st_mtime_ns) for p in Path(path).iterdir() if p.is_file() and (p.name == 'README.md') == readme)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    ap.add_argument('--only')
    ap.add_argument('--skip-pairs', action='store_true')
    ap.add_argument('--replace', action='store_true')
    a = ap.parse_args()
    out = Output(a.output, a.replace)
    only = None if not a.only else {x.strip() for x in a.only.split(',')}
    watched = [rn.SERIES, rn.RUNS, rn.CODEX, rn.ROOT / 'data' / '2026-11-28-nct-N0721-review-reply', rn.ROOT / 'data' / '2026-11-26-nct-N0721-handoff']
    before = {str(p): folder_state(p) for p in watched}
    before_readme = {str(p): folder_state(p, readme=True) for p in watched}
    ctx = dict(skip_pairs=a.skip_pairs, passports={})
    began = time.time()
    results = dict(author='claude', date='2026-11-28', task='research/2026-11-28-nct-N0721-analyzers-handoff.md', new_ODE_integrations=0,
                   code={n: sc.file_sha256(B / n) for n in ('schema.py', 'metrics.py', 'compare.py', 'runs.py', 'output.py', 'tests.py')},
                   interpreter=sys.executable, numpy=np.__version__, adapter=sc.ADAPTER_VERSION, metric_definitions=mt.DEFINITIONS_VERSION, alignment_rule=cmp.RULE, checks={})
    for number, title, inputs, fn in CHECKS:
        if only is not None and str(number) not in only:
            continue
        t0 = time.time()
        print('check %-3s %s' % (number, title), flush=True)
        try:
            ok, detail = fn(ctx)
            status = 'not_assessed' if ok is None else 'passed' if ok else 'failed'
        except Exception:
            status, detail = 'failed', dict(error=traceback.format_exc())
        results['checks'][str(number)] = dict(title=title, inputs=inputs, status=status, seconds=round(time.time() - t0, 2), detail=detail)
        print('      -> %s (%.1f s)' % (status, time.time() - t0), flush=True)
        if status == 'failed' and 'error' in detail:
            print(detail['error'], flush=True)
    after = {str(p): folder_state(p) for p in watched}
    changed = [k for k in before if before[k] != after[k]]
    readme = [k for k in before_readme if before_readme[k] != folder_state(k, readme=True)]
    results['inputs_untouched'] = dict(watched_folders=[rn.rel(p) for p in watched], changed=[rn.rel(k) for k in changed],
                                       readme_rewritten_meanwhile=[rn.rel(k) for k in readme],
                                       note='names, sizes and modification times of the files of the input folders before and after the checks; README.md is listed separately '
                                            'because the navigation tool of the project rewrites it from any session, and it is not an input of the checks')
    results['seconds_total'] = round(time.time() - began, 1)
    st = [v['status'] for v in results['checks'].values()]
    results['summary'] = dict(passed=st.count('passed'), failed=st.count('failed'), not_assessed=st.count('not_assessed'), inputs_changed=len(changed))
    suffix = '' if only is None and not a.skip_pairs else '_partial'
    out.write('test_results%s.json' % suffix, results)
    for name, p in ctx['passports'].items():
        out.write('passport_example_%s.json' % name, p)
    print('SUMMARY', results['summary'], 'total %.1f s' % results['seconds_total'], '-> written:', out.written)
    return 0 if st.count('failed') == 0 and not changed else 1


if __name__ == '__main__':
    sys.exit(main())
