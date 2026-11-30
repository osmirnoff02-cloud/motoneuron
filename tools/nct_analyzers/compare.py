"""[claude] 2026-11-28. Comparisons of saved trajectories by name and passport: time alignment, strict pairs, windows, stage chains,
paired load / control, transfer of absolute tolerances (N07.2.1).  Read-only; nothing is integrated; importing runs nothing.

Statuses: 'passed' / 'failed' / 'not_assessed' (with a reason).  A window that cannot be evaluated is never 'passed' and never a zero error.

Time alignment
  declared rule 'exact-1' (new):  keys are time_s - origin of the own run, as float64, WITHOUT rounding.  Two rows are the same time only if
      their keys are equal (tolerance_s = 0) or, when a tolerance is given explicitly, closer than the tolerance, which must be smaller than
      half of the smallest spacing of distinct times in either grid (otherwise the alignment is ambiguous and refused).  A time that occurs
      k times in one run (rows before / after an event) must occur k times in the other; then the occurrences are compared one by one.
      Different multiplicities are an ambiguity: refused unless repeated='last' is chosen explicitly.  Points present in one grid only are
      counted and listed, never interpolated.  A window whose bounds are outside the common grid is not assessed.
  historical rule (regression only):  the rule of analyze_loads_claude.common of the 2026-11-21 series: keys rounded to 1 ms, the
      intersection of the keys, the LAST occurrence of each key.
"""
import numpy as np
from schema import SchemaError, object_digest
import metrics as mt

THRESHOLD = 3e-5                 # historical criterion of the series; not changed here
SELECTED_THRESHOLD = 1e-3
EXCHANGE = ('_bath_added', '_bath_removed', '_axial_amount', '_membrane_in', '_membrane_out')   # the 16 signed ion-exchange ledgers of the series
RULE = 'exact-1'


def not_assessed(reason):
    return dict(status='not_assessed', reason=reason)


def rounding_audit(t, decimals=3):
    """How many distinct times a rounding to `decimals` would merge (the reason the historical rule is unsafe for short / electrical grids)."""
    u = np.unique(np.asarray(t, float))
    return dict(distinct=int(len(u)), distinct_after_rounding=int(len(np.unique(np.round(u, decimals)))), merged=int(len(u) - len(np.unique(np.round(u, decimals)))))


def align_historical(ka, kb):
    """analyze_loads_claude.common, verbatim logic (keys already relative to the origin of each run)."""
    ra, rb = np.round(ka, 3), np.round(kb, 3)
    t = np.intersect1d(ra, rb)
    ia = np.array([np.flatnonzero(ra == x)[-1] for x in t], int)
    ib = np.array([np.flatnonzero(rb == x)[-1] for x in t], int)
    return dict(rule='historical: 1 ms rounding, last occurrence', t=t, ia=ia, ib=ib, common_rows=int(len(t)),
                rounding=dict(a=rounding_audit(ka), b=rounding_audit(kb)))


def align(ka, kb, tolerance_s=0., repeated='all'):
    """Declared rule 'exact-1'.  ka, kb: non-decreasing times relative to the origin of each run."""
    ka, kb = np.asarray(ka, float), np.asarray(kb, float)
    if np.any(np.diff(ka) < 0) or np.any(np.diff(kb) < 0):
        raise SchemaError('time decreases')
    if repeated not in ('all', 'last'):
        raise SchemaError('repeated must be all or last')
    ua, ca = np.unique(ka, return_counts=True)
    ub, cb = np.unique(kb, return_counts=True)
    if tolerance_s < 0:
        raise SchemaError('negative tolerance')
    if tolerance_s > 0:
        gaps = [np.diff(u).min() for u in (ua, ub) if len(u) > 1]
        if gaps and tolerance_s >= min(gaps) / 2:
            raise SchemaError('ambiguous alignment: tolerance %g s is not below half of the smallest spacing %g s' % (tolerance_s, min(gaps)))
        j = np.clip(np.searchsorted(ub, ua), 1, len(ub) - 1) if len(ub) > 1 else np.zeros(len(ua), int)
        j = np.where(np.abs(ub[np.maximum(j - 1, 0)] - ua) <= np.abs(ub[j] - ua), np.maximum(j - 1, 0), j)
        ok = np.abs(ub[j] - ua) <= tolerance_s
        pa, pb = np.flatnonzero(ok), j[ok]
    else:
        _, pa, pb = np.intersect1d(ua, ub, return_indices=True)
    first_a, first_b = np.searchsorted(ka, ua), np.searchsorted(kb, ub)
    ia, ib, conflicts = [], [], []
    for a, b in zip(pa, pb):
        na, nb = int(ca[a]), int(cb[b])
        if na == nb and repeated == 'all':
            ia += list(range(first_a[a], first_a[a] + na))
            ib += list(range(first_b[b], first_b[b] + nb))
        elif repeated == 'last':
            ia.append(first_a[a] + na - 1)
            ib.append(first_b[b] + nb - 1)
        else:
            conflicts.append(dict(time_s=float(ua[a]), occurrences_a=na, occurrences_b=nb))
    if conflicts:
        raise SchemaError('ambiguous alignment: %d times occur a different number of times in the two runs (first: %s); choose repeated=last explicitly' % (len(conflicts), conflicts[0]))
    ia, ib = np.array(ia, int), np.array(ib, int)
    only_a, only_b = np.setdiff1d(np.arange(len(ua)), pa), np.setdiff1d(np.arange(len(ub)), pb)
    return dict(rule='%s, tolerance %g s, repeated=%s' % (RULE, tolerance_s, repeated), t=ka[ia] if len(ia) else np.array([]), ia=ia, ib=ib, common_rows=int(len(ia)),
                common_times=int(len(pa)), only_in_a=int(len(only_a)), only_in_b=int(len(only_b)),
                first_only_in_a=[float(x) for x in ua[only_a][:5]], first_only_in_b=[float(x) for x in ub[only_b][:5]],
                repeated_times_a=int((ca > 1).sum()), repeated_times_b=int((cb > 1).sum()), grids_identical=bool(len(ka) == len(kb) and np.array_equal(ka, kb)))


def window_stats(th, y, lo, hi, min_points=10):
    """Mean, relative range and trend in [lo, hi] (hours).  The window must lie inside the data."""
    th, y = np.asarray(th, float), np.asarray(y, float)
    if len(th) == 0 or lo < th[0] - 1e-9 or hi > th[-1] + 1e-9:
        return not_assessed('window %g..%g h is outside the data %s' % (lo, hi, ('%g..%g h' % (th[0], th[-1])) if len(th) else '(empty)'))
    m = (th >= lo - 1e-9) & (th <= hi + 1e-9) & np.isfinite(y)
    if m.sum() < min_points:
        return not_assessed('window %g..%g h holds %d points, fewer than %d' % (lo, hi, int(m.sum()), min_points))
    yy, tt = y[m], th[m]
    mean = float(np.mean(yy))
    scale = max(abs(mean), 1e-300)
    return dict(status='assessed', mean=mean, relative_range=float((yy.max() - yy.min()) / scale),
                trend_per_day=float(np.polyfit(tt - tt[0], yy, 1)[0] * 24 / scale), points=int(m.sum()))


def stationarity(th, series, end_h, window_h, relative_range, abs_trend_per_day, floor=1e-6):
    """The rule of protocol.json (preparation.stationarity) with explicit statuses per observable."""
    out = {}
    for name, y in series.items():
        w1, w2 = window_stats(th, y, end_h - 2 * window_h, end_h - window_h), window_stats(th, y, end_h - window_h, end_h)
        if 'mean' not in w1 or 'mean' not in w2:
            out[name] = dict(status='not_assessed', reason=(w2 if 'mean' not in w2 else w1)['reason'])
            continue
        if abs(w2['mean']) < floor:
            out[name] = dict(status='not_judged_below_floor', previous_window=w1, last_window=w2)
            continue
        ok = all(w['relative_range'] < relative_range and abs(w['trend_per_day']) < abs_trend_per_day for w in (w1, w2))
        out[name] = dict(status='stationary' if ok else 'not_stationary', previous_window=w1, last_window=w2)
    return out


# ----------------------------------------------------------------------------------------------------------- compatibility
PHYSICAL_SETUP_RULE = 'physical-setup-1'
LOAD_FIELDS = ('activity', 'oxidant', 'transport_supports')     # what a declared load may consist of


def deep_differences(x, y, limit=12):
    """Paths at which two JSON-like values differ (every key, every list element; NaN equals NaN)."""
    out = []

    def walk(u, v, path):
        if len(out) >= limit:
            return
        if isinstance(u, dict) and isinstance(v, dict):
            for k in sorted(set(u) | set(v), key=str):
                q = '%s.%s' % (path, k) if path else str(k)
                if k not in u or k not in v:
                    out.append(q + ' (in one run only)')
                else:
                    walk(u[k], v[k], q)
        elif isinstance(u, (list, tuple)) and isinstance(v, (list, tuple)):
            if len(u) != len(v):
                out.append('%s (length %d vs %d)' % (path, len(u), len(v)))
            else:
                for i, (m, n) in enumerate(zip(u, v)):
                    walk(m, n, '%s[%d]' % (path, i))
        elif u != v and not (isinstance(u, float) and isinstance(v, float) and u != u and v != v):
            out.append(path or '(value)')
    walk(x, y, '')
    return out


def _sources(passport):
    return {k: v for k, v in (passport.get('sources') or {}).items() if k != 'now'}        # 'now' = hashes of live files at reading time, not the run version


def compatibility(A, B, kind, load_fields=(), archival=False):
    """Is the comparison physically meaningful?  Returns (problems, notes, report); any problem forbids the comparison.

    kind 'strict_pair'       one physical setup, only declared solver settings may differ
         'same_preparation'  a load against its own control: the same setup and prepared state; only the declared load_fields may differ
         'stage_joint'       consecutive stages of one run (B follows A): the same setup; schedules belong to each stage
         'common_observables' two different configurations, declared observables only (no setup check; never a convergence statement)
    The physical setup is: every key of the saved configuration (geometry included), the identity of the configuration (fingerprints, or two
    complete saved configurations), resource branch and parameters, source version, transport supports and the external schedules (forcing).
    Equal start states do not prove equal equations.  A missing piece of evidence is a refusal; archival=True turns it into a stated limitation
    of the result (for restored passports), never into silent acceptance.  A difference is never excused by archival."""
    problems, notes, gaps, observed = [], [], [], []
    pa, pb = A.passport, B.passport
    sa, sb = A.competitor, B.competitor
    rep = dict(rule=PHYSICAL_SETUP_RULE, kind=kind, archival=bool(archival))
    if kind == 'common_observables':
        if sa != sb:
            notes.append('competitor branch differs (%s vs %s): only declared common observables are compared; this is not a convergence check' % (sa, sb))
        return problems, notes, rep
    if kind not in ('strict_pair', 'same_preparation', 'stage_joint'):
        raise SchemaError('unknown comparison kind')
    bad_fields = [f for f in load_fields if f not in LOAD_FIELDS]
    if bad_fields or (load_fields and kind != 'same_preparation'):
        raise SchemaError('load fields %s are not allowed here (allowed for a load / control pair: %s)' % (list(load_fields), LOAD_FIELDS))
    synthetic = pa.get('kind') == 'synthetic' and pb.get('kind') == 'synthetic'
    # 1. states
    if set(A.table.analysis) != set(B.table.analysis):
        only = sorted(set(A.table.analysis) ^ set(B.table.analysis))
        problems.append('different state names (%d names in one run only, e.g. %s)' % (len(only), only[:3]))
    elif A.table.analysis != B.table.analysis:
        notes.append('column order differs; columns are matched by name')
    if sa != sb:
        problems.append('competitor branch differs: %s vs %s (an absent branch and an explicit zero pool are different systems)' % (sa, sb))
    # 2. the saved configuration, every key
    for run in (A, B):
        d = run.passport.get('config_sha256_sorted_json')
        if d is not None and d != object_digest(run.config):
            problems.append('the configuration of %s was changed after its passport was issued' % (run.label or 'a run'))
    diff = deep_differences(A.config, B.config)
    rep['configuration'] = dict(top_level_keys_compared=len(set(A.config) | set(B.config)), differences=diff)
    if diff:
        problems.append('parameters differ: ' + ', '.join(diff[:6]) + (' ...' if len(diff) > 6 else ''))
    # 3. identity of the configuration
    fa, fb = pa.get('config_fingerprint'), pb.get('config_fingerprint')
    confirmed = False
    if fa and fb:
        load_free = all((q.get('fingerprint_scope') or {}).get('includes_forcing') is False for q in (pa, pb))
        rep['fingerprints'] = 'both present, ' + ('equal' if fa == fb else 'different')
        if fa == fb:
            confirmed = True
        elif kind == 'same_preparation' and not load_free:
            notes.append('fingerprints differ and are not declared free of the load: the decision rests on the full comparison of the configurations')
        else:
            problems.append('configuration fingerprints differ')
    else:
        rep['fingerprints'] = 'not available for both runs'
    if not confirmed and not diff:
        if pa.get('config_complete') is True and pb.get('config_complete') is True:
            notes.append('no pair of equal fingerprints: the identity of the configuration rests on the comparison of two complete saved configurations')
        else:
            gaps.append('identity of the configuration (no pair of equal fingerprints, and the saved configurations are not both complete)')
    rep['configuration_link_of_each_run'] = [(q.get('fingerprint_check') or {}).get('status') for q in (pa, pb)]
    # 4. transport supports
    va, vb = (pa.get('transport_supports') or {}).get('values'), (pb.get('transport_supports') or {}).get('values')
    if va is None or vb is None:
        gaps.append('transport supports (not recorded for both runs)')
    elif va != vb:
        what = {k: (va.get(k), vb.get(k)) for k in sorted(set(va) | set(vb)) if va.get(k) != vb.get(k)}
        if kind == 'same_preparation' and 'transport_supports' in load_fields:
            observed.append('transport_supports')
        elif kind == 'stage_joint':
            notes.append('transport supports change at the joint: %s' % what)
        else:
            problems.append('transport supports differ: %s' % what)
    # 5. resources
    if pa.get('resources') != pb.get('resources'):
        problems.append('resource branch or resource parameters differ: ' + ', '.join(deep_differences(pa.get('resources') or {}, pb.get('resources') or {})[:4]))
    # 6. external schedules
    xa, xb = pa.get('forcing'), pb.get('forcing')
    if kind != 'stage_joint':
        if xa is None or xb is None:
            gaps.append('external schedules (forcing not recorded for both runs)')
        else:
            for key in sorted(set(xa) | set(xb)):
                if xa.get(key) != xb.get(key):
                    if kind == 'same_preparation' and key in load_fields:
                        observed.append(key)
                    else:
                        problems.append('external schedule differs: %s' % key + (' (not among the declared load fields %s)' % (list(load_fields),) if kind == 'same_preparation' else ''))
    # 7. source version
    if _sources(pa) != _sources(pb):
        problems.append('source versions differ: ' + ', '.join(deep_differences(_sources(pa), _sources(pb))[:4]))
    elif not _sources(pa) and not synthetic:
        gaps.append('source version (not recorded)')
    # 8. origin of the state
    ca, cb = pa.get('checkpoint') or {}, pb.get('checkpoint') or {}
    if kind == 'stage_joint':
        link = (cb.get('start_checkpoint_digest'), ca.get('digest'))
        if link[0] and link[1]:
            if link[0] != link[1]:
                problems.append('the later stage did not start from the checkpoint of the earlier stage')
            rep['checkpoint_link'] = 'confirmed' if link[0] == link[1] else 'different'
        else:
            rep['checkpoint_link'] = 'not recorded'
    else:
        if ca.get('start_checkpoint_digest') and cb.get('start_checkpoint_digest') and ca['start_checkpoint_digest'] != cb['start_checkpoint_digest']:
            problems.append('the runs started from different checkpoints')
        if pa['time'].get('origin_s') != pb['time'].get('origin_s'):
            problems.append('different time origin: %s vs %s' % (pa['time'].get('origin_s'), pb['time'].get('origin_s')))
        if not problems:
            b0 = B.state[0, B.table.indices(A.table.analysis)] if A.table.analysis != B.table.analysis else B.state[0]
            if A.time_s[0] != B.time_s[0] or not np.array_equal(A.state[0], b0):
                problems.append('the runs do not start from the same state at the same time')
    # missing evidence
    if gaps:
        rep['unconfirmed'] = gaps
        if archival:
            notes.append('ARCHIVAL comparison: not confirmed and to be read as a limitation of this result: ' + '; '.join(gaps))
        else:
            problems.append('the physical setup cannot be confirmed: ' + '; '.join(gaps) + ' (a restored passport can be compared only with archival=True; the result then carries these limits)')
    rep['solver_settings_differ'] = pa.get('solver') != pb.get('solver')
    if kind == 'same_preparation':
        rep['declared_load_fields'], rep['observed_load_differences'] = list(load_fields), observed
        if not observed and not problems:
            notes.append('the two runs do not differ in any declared load field')
    return problems, notes, rep


def _columns_of(B, A):
    return B.state if A.table.analysis == B.table.analysis else B.state[:, B.table.indices(A.table.analysis)]


def ledger_names(table):
    return [n for n in table.analysis if any(w in n for w in EXCHANGE)]


def strict_pair(A, B, mode='declared', tolerance_s=0., repeated='all', after_h=24., end_h=72., expected_ledgers=None, min_common_rows=10, archival=False):
    """Coarser run A against finer run B.  mode='historical' reproduces analyze_loads_claude.pair of the 2026-11-21 series;
    mode='declared' uses the alignment rule exact-1.  The criterion itself is the historical one in both modes."""
    problems, notes, setup = compatibility(A, B, 'strict_pair', archival=archival)
    if problems:
        raise SchemaError('not a strict pair: ' + '; '.join(problems))
    ka, kb = A.time_s - A.passport['time']['origin_s'], B.time_s - B.passport['time']['origin_s']
    al = align_historical(ka, kb) if mode == 'historical' else align(ka, kb, tolerance_s, repeated)
    out = dict(mode=mode, alignment={k: v for k, v in al.items() if k not in ('t', 'ia', 'ib')}, notes=notes, physical_setup=setup, criterion='max |fine - coarse| / (1 + |coarse|) < %g over all common rows and states' % THRESHOLD,
               rows_a=int(len(ka)), rows_b=int(len(kb)))
    if al['common_rows'] == 0:
        out.update(status='not_assessed', scaled_status='not_assessed', common_rows=0, reason='no common time points')
        return out
    if mode != 'historical':
        # a pair that shares only its start is not a convergence statement: the common grid must be long enough and reach the end of both runs
        why = None
        if al['common_rows'] < min_common_rows:
            why = 'only %d common rows, fewer than %d' % (al['common_rows'], min_common_rows)
        elif ka[al['ia'][-1]] != ka[-1] or kb[al['ib'][-1]] != kb[-1]:
            why = 'the common grid ends at %g s, before the end of the runs (%g s, %g s)' % (al['t'][-1], ka[-1], kb[-1])
        if why is not None:
            out.update(status='not_assessed', scaled_status='not_assessed', common_rows=al['common_rows'], reason=why)
            return out
    ia, ib, th = al['ia'], al['ib'], al['t'] / 3600.
    a, b = A.state[ia], _columns_of(B, A)[ib]
    sc = np.abs(b - a) / (1 + np.abs(a))
    names = A.table.analysis
    i, j = np.unravel_index(np.argmax(sc), sc.shape)
    rows, per_state = sc.max(1), sc.max(0)
    led = np.array([any(w in n for w in EXCHANGE) for n in names])
    out.update(common_rows=int(len(th)), max_scaled=float(sc.max()), max_scaled_at=dict(state=names[j], saved_name=A.table.saved[j], time_h=float(th[i])),
               scaled_status='passed' if sc.max() < THRESHOLD else 'failed', rows_over_threshold=int((rows > THRESHOLD).sum()),
               states_with_scaled_error_over_1e_5=int((per_state > 1e-5).sum()), last_common_time_h=float(th[-1]))
    late = th >= after_h
    out['max_scaled_after_%gh' % after_h] = float(rows[late].max()) if late.any() else not_assessed('no common rows at or after %g h (the pair ends at %g h)' % (after_h, th[-1]))
    out['max_scaled_at_%gh' % end_h] = float(rows[-1]) if abs(th[-1] - end_h) < 1e-9 else not_assessed('the common grid ends at %g h, not at %g h' % (th[-1], end_h))
    # the exchange ledgers stay in the diagnosis, one row per ledger
    ln = [n for n, m in zip(names, led) if m]
    if expected_ledgers is not None and len(ln) != expected_ledgers:
        notes.append('%d exchange ledgers found, %d expected' % (len(ln), expected_ledgers))
    ledgers = []
    for n in ln:
        k = A.table.index(n)
        x, y = a[:, k], b[:, k]
        d = y - x
        rng = float(x.max() - x.min())
        row = dict(ledger=n, max_scaled=float(per_state[k]), status='passed' if per_state[k] < THRESHOLD else 'failed', max_abs_difference=float(np.abs(d).max()),
                   range=rng, difference_over_range=float(np.abs(d).max() / rng) if rng else None, difference_at_end=float(d[-1]))
        if len(th) >= 3 and th[-1] > th[0]:
            row['difference_slope_per_day'] = float(np.polyfit(th / 24., d, 1)[0])
        gross = float(np.abs(np.diff(y)).sum())
        row['gross_throughput'] = gross
        ledgers.append(row)
    if ledgers:
        w = max(ledgers, key=lambda q: q['max_scaled'])
        out['exchange_ledgers'] = dict(n=len(ledgers), max_scaled=w['max_scaled'], worst=w['ledger'], max_abs_difference=w['max_abs_difference'], range_of_that_ledger=w['range'],
                                       difference_over_range=w['difference_over_range'], rows=ledgers,
                                       note='the candidate dimensional scale of a future protocol is reported separately (candidate_ledger_scale); it changes no status here')
    else:
        out['exchange_ledgers'] = dict(n=0, status='not_applicable', reason='no exchange ledgers in this schema')
    if (~led).any():
        k = int(np.argmax(np.where(led, -1, per_state)))
        out['other_states'] = dict(max_scaled=float(per_state[k]), worst=names[k], status='passed' if per_state[k] < THRESHOLD else 'failed')
    # pre-registered observables, by name
    oa, ob = mt.selected(A), mt.selected(B)
    rel = {}
    for n in mt.PREREGISTERED:
        xa, xb = oa[n][ia], ob[n][ib]
        if np.isnan(xa).any() or np.isnan(xb).any():
            rel[n] = not_assessed('the observable is undefined at some common points')
        elif np.max(np.abs(xa)) > 1e-6:
            rel[n] = float(np.max(np.abs(xb - xa) / np.maximum(np.abs(xa), 1e-300)))
        else:
            rel[n] = not_assessed('the observable stays below 1e-6 of its unit: the relative error is not judged (rule of the series)')
    judged = {k: v for k, v in rel.items() if isinstance(v, float)}
    out['selected_relative'] = rel
    if len(judged) == len(mt.PREREGISTERED):
        w = max(judged, key=judged.get)
        out.update(selected_max_relative=judged[w], selected_worst=w, selected_status='passed' if judged[w] < SELECTED_THRESHOLD else 'failed')
    else:
        out.update(selected_status='not_assessed', selected_reason='not all pre-registered observables could be judged: %s' % sorted(set(rel) - set(judged)))
    out['status'] = 'passed' if out['scaled_status'] == 'passed' and out['selected_status'] == 'passed' else 'failed' if 'failed' in (out['scaled_status'], out['selected_status']) else 'not_assessed'
    return out


def candidate_ledger_scale(A, B, mode='historical'):
    """Candidate dimensional scale S(t) = P0 + G(t) of ledgers.py (2026-11-28): P0 = the audited pool at the start (times the
    compartment volume for axial amounts), G = gross throughput.  A proposal for a future protocol; no acceptance criterion."""
    geo = A.passport['geometry_units']
    if geo.get('soma_volume_um3') is None:
        return dict(status='not_applicable', reason='compartment volumes are not in the passport')
    vs = geo['soma_volume_um3']
    vp = np.pi * geo['process_radius_um'] ** 2 * geo['process_length_um'] * geo['process_accessible_fraction']
    ka, kb = A.time_s - A.passport['time']['origin_s'], B.time_s - B.passport['time']['origin_s']
    al = align_historical(ka, kb) if mode == 'historical' else align(ka, kb)
    rows = []
    for n in ledger_names(A.table):
        side, ion = n.split('_')[0], n.split('_')[1]
        pool = '%s_%s_i_uM' % (side, ion)
        if not A.has(pool):
            rows.append(dict(ledger=n, status='not_applicable', reason='pool state %s not in the schema' % pool))
            continue
        x, y = A.col(n)[al['ia']], B.col(n)[al['ib']]
        p0 = float(B.col(pool)[al['ib']][0]) * ((vs if side == 'soma' else vp) if n.endswith('_uM_um3') else 1.)
        S = p0 + np.r_[0., np.cumsum(np.abs(np.diff(y)))]
        rows.append(dict(ledger=n, P0=p0, candidate_scaled_max=float(np.max(np.abs(y - x) / S)), original_scaled_max=float(np.max(np.abs(y - x) / (1 + np.abs(x))))))
    return dict(status='reported', definition='|difference| / (P0 + gross throughput up to t); proposal only', rows=rows)


# ------------------------------------------------------------------------------------------------------- stages and pairs
def chain(runs, archival=False):
    """Concatenate consecutive stages of one run.  Every stage must have the physical setup of the previous one (compatibility, kind
    'stage_joint') and must start exactly where the previous one ended.  Two missing fingerprints are not evidence of a common configuration."""
    first = runs[0]
    tm, st, limits, joints = [first.time_s], [first.state], [], []
    for prev, nxt in zip(runs[:-1], runs[1:]):
        if nxt.table.analysis_sha256 != first.table.analysis_sha256 or nxt.table.physical_sha256 != first.table.physical_sha256:
            raise SchemaError('stage joint: different schema (%s after %s)' % (nxt.label, prev.label))
        problems, notes, rep = compatibility(prev, nxt, 'stage_joint', archival=archival)
        if problems:
            raise SchemaError('stage joint (%s after %s): %s' % (nxt.label, prev.label, '; '.join(problems)))
        if nxt.time_s[0] != prev.time_s[-1]:
            raise SchemaError('stage joint: %s starts at %.17g s, %s ends at %.17g s' % (nxt.label, nxt.time_s[0], prev.label, prev.time_s[-1]))
        if not np.array_equal(nxt.state[0], prev.state[-1]):
            raise SchemaError('stage joint: %s does not start at the end state of %s' % (nxt.label, prev.label))
        limits += ['joint %s -> %s: %s' % (prev.label, nxt.label, g) for g in rep.get('unconfirmed', [])]
        joints.append(dict(after=prev.label, stage=nxt.label, fingerprints=rep['fingerprints'], checkpoint_link=rep.get('checkpoint_link'), notes=notes))
        tm.append(nxt.time_s[1:])
        st.append(nxt.state[1:])
    time_s = np.concatenate(tm)
    p = dict(first.passport, kind='chain of stages', trajectory=dict(kind='chain', stages=[r.passport['trajectory'] for r in runs]),
             time=dict(first.passport['time'], rows=int(len(time_s)), last_s=float(time_s[-1])), forcing_by_stage=[r.passport.get('forcing') for r in runs],
             joints=joints, limitations=list(first.passport.get('limitations', [])) + limits)
    return mt.Run(p, first.table, time_s, np.vstack(st), label='+'.join(r.label for r in runs))


def paired_difference(load, control, names, mode='declared', tolerance_s=0., repeated='all', load_fields=('activity',), archival=False):
    """Load minus its own control at the same time, for named observables or states.  Both must have the same physical setup and start from
    the same prepared state; they may differ only in the DECLARED load_fields (default: the activity schedule, the definition of a load branch
    of the 2026-11-21 series).  Any other difference of schedules, supports, resources or parameters is a refusal."""
    problems, notes, setup = compatibility(load, control, 'same_preparation', load_fields=load_fields, archival=archival)
    if problems:
        raise SchemaError('not a load / control pair of one preparation: ' + '; '.join(problems))
    ka, kb = load.time_s - load.passport['time']['origin_s'], control.time_s - control.passport['time']['origin_s']
    al = align_historical(ka, kb) if mode == 'historical' else align(ka, kb, tolerance_s, repeated)
    ol, _, _ = mt.observables(load)
    oc, _, _ = mt.observables(control)
    get = lambda o, run, n: o[n] if n in o else run.col(n)          # a metric of this package, otherwise a state by its analysis name
    return dict(alignment={k: v for k, v in al.items() if k not in ('t', 'ia', 'ib')}, notes=notes, physical_setup=setup, time_h=al['t'] / 3600.,
                difference={n: get(ol, load, n)[al['ia']] - get(oc, control, n)[al['ib']] for n in names})


def common_observables(A, B, names):
    """End values of declared observables of two DIFFERENT configurations.  Not a convergence check of the whole system."""
    _, notes, _ = compatibility(A, B, 'common_observables')
    oa, _, sa = mt.observables(A)
    ob, _, sb = mt.observables(B)
    rows = {}
    for n in names:
        if n in oa and n in ob:
            rows[n] = dict(a_end=float(oa[n][-1]), b_end=float(ob[n][-1]))
        else:
            rows[n] = dict(status='not_applicable', reason='not available in both runs', a=sa.get(n), b=sb.get(n))
    return dict(kind='declared common observables of two different configurations; not a strict convergence of the system', notes=notes, rows=rows)


def common_state_difference(A, B, row_a=0, row_b=0):
    """States that two runs of DIFFERENT schemas have in common, compared by name at one row each (for example the initial states).
    Replaces the positional comparison of a prefix of the state vector."""
    common = [n for n in A.table.analysis if B.table.has(n)]
    a, b = A.state[row_a, A.table.indices(common)], B.state[row_b, B.table.indices(common)]
    d = np.flatnonzero(a != b)
    return dict(common_states=len(common), only_in_a=[n for n in A.table.analysis if not B.table.has(n)], only_in_b=[n for n in B.table.analysis if not A.table.has(n)],
                differing=[common[i] for i in d], max_abs_difference=float(np.max(np.abs(a[d] - b[d]))) if len(d) else 0.)


# --------------------------------------------------------------------------------------------------------- tolerances
def transfer_atol(old_table, old_atol, new_table, proposal=None):
    """Carry absolute tolerances to another schema by unique analysis name.  Old values are kept exactly; states the old vector does not
    cover get NO value: they are listed, and a proposal (if given) is returned separately and applied only on request of the caller."""
    old_atol = list(old_atol)
    if len(old_atol) != len(old_table):
        raise SchemaError('the tolerance vector has %d entries, its schema has %d states' % (len(old_atol), len(old_table)))
    by_name = dict(zip(old_table.analysis, old_atol))
    vec, uncovered = [], []
    for n in new_table.analysis:
        if n in by_name:
            vec.append(by_name[n])
        else:
            vec.append(None)
            uncovered.append(n)
    dropped = [n for n in old_table.analysis if not new_table.has(n)]
    moved = sum(1 for n in old_table.analysis if new_table.has(n) and new_table.index(n) != old_table.index(n))
    out = dict(states=len(vec), carried=len(vec) - len(uncovered), carried_exactly=True, moved_to_another_index=int(moved), uncovered=uncovered, dropped_from_old=dropped,
               atol=vec, source_schema=old_table.physical_sha256, target_schema=new_table.physical_sha256, rule='by unique analysis name; the unit is part of the name')
    if proposal is not None:
        prop = {}
        for n in uncovered:
            if n in proposal:
                src = proposal[n]
                if src not in by_name:
                    raise SchemaError('proposal for %s refers to %s, which the old vector does not cover' % (n, src))
                prop[n] = dict(value=by_name[src], rule='same absolute tolerance as %s (same unit and compartment, analogous species)' % src)
        out['proposal'] = dict(status='proposal only: needs a protocol decision before any run', values=prop, still_uncovered=[n for n in uncovered if n not in prop])
    return out


def apply_proposal(transfer):
    """Explicit second step: fill the uncovered states with the proposal.  Refuses if anything stays uncovered."""
    prop = transfer.get('proposal')
    if prop is None or prop['still_uncovered']:
        raise SchemaError('uncovered tolerances remain: %s' % (transfer['uncovered'] if prop is None else prop['still_uncovered']))
    names = dict(prop['values'])
    vec, k = [], 0
    for v in transfer['atol']:
        if v is None:
            vec.append(names[transfer['uncovered'][k]]['value'])
            k += 1
        else:
            vec.append(v)
    return vec
