"""Experiment 03: tables and figure from the compact reference (STMN2 under reduced TDP-43 production, and its return).

[claude] 2026-12-09, public name experiments/tdp43-stmn2-recovery/analyze.py.  Port of the research analysis of the
STMN2 experiment (Experiment 02 session, start = rest point, 2026-12-08/09) to the compact reference of this folder.

Usage: python -I -B -X utf8 analyze.py REFERENCE OUT [--no-figure]

  REFERENCE  folder written by extract_reference.py (this folder: reference/g2_release)
  OUT        new folder (must not exist): summary.json, tables.md, courses.csv, figure.png

Branches (hours after the time label 2528 h of the start state):
  control  ctl                  rest, 0-672 h
  loss50   lossh00024           gross TARDBP precursor transcription x0.5 from 24 h (the Experiment 02 branch)
  loss25   lossp75h00024        x0.25 from 24 h
  return   returnh00024h00192   x0.5 from 24 h to 192 h, then production back to normal, up to 528 h
Every quantity is divided by the control at the same hour.  The separate axonal delivery link (axon_delivery.py,
not part of the neuron) is driven by the saved series of STMN2 mRNA and STMN2 protein in the cell body.
Scenario calculation of one parameter point; not a measurement and not a human calibration.
"""
import sys
import csv
import json
import importlib.util
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BRANCH_H, RETURN_H = 24, 192
TABLE_H = (24, 48, 72, 120, 168, 192, 216, 264, 360, 528, 672)
LINKS = ('fast', 'base', 'slow', 'long', 'base_loss')
SOURCES = {'control': 'ctl', 'loss50': 'lossh00024', 'loss25': 'lossp75h00024', 'return': 'returnh00024h00192'}
COLOR = {'control': '#257de0', 'loss50': '#f47230', 'loss25': '#00b894', 'return': '#f2a600'}
NAME = {'control': 'control', 'loss50': 'TDP-43 production x0.5', 'loss25': 'TDP-43 production x0.25',
        'return': 'return after 168 h at x0.5'}
RATIO = ('tdp_intact', 'tdp_nuclear', 'tardbp_precursor', 'stmn2_precursor', 'stmn2_productive', 'stmn2_mrna', 'stmn2_body',
         'stmn2_axon', 'regrowth', 'kcnq_wt_soma')


def load_bench():
    spec = importlib.util.spec_from_file_location('axon_delivery', HERE / 'axon_delivery.py')
    bench = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bench)
    return bench


def read_history(path):
    with open(path, encoding='utf8', newline='') as f:
        rows = list(csv.reader(f))
    names = rows[0][1:]
    hours = np.array([int(r[0]) for r in rows[1:]], float)
    values = np.array([[float(v) for v in r[1:]] for r in rows[1:]], float)
    return hours, {n: values[:, k] for k, n in enumerate(names)}


def derived(c):
    """Named readouts from the reported columns."""
    tdp = c['TDP_U'] + c['TDP_P']
    return dict(tdp_intact=tdp, tdp_nuclear=tdp * c['nuclear_intact_TDP_fraction'], nuclear_share=c['nuclear_intact_TDP_fraction'],
                tardbp_precursor=c['TARDBP_precursor_RNA'], stmn2_precursor=c['STMN2_precursor_RNA'],
                stmn2_productive=c['STMN2_nuclear_productive_RNA'], stmn2_cryptic=c['STMN2_cryptic_RNA'],
                stmn2_cryptic_share=c['STMN2_cryptic_RNA'] / (c['STMN2_nuclear_productive_RNA'] + c['STMN2_cryptic_RNA']),
                stmn2_mrna=c['STMN2_mRNA'], stmn2_body=c['STMN2_body_proxy'], stmn2_axon=c['STMN2_axon_proxy'],
                regrowth=c['regrowth_support_index'], kcnq_delta_share=c['KCNQ_delta_RNA'] / (c['KCNQ_WT_RNA'] + c['KCNQ_delta_RNA']),
                kcnq_wt_soma=c['KCNQ_WT_soma_surface'], soma_voltage=c['soma_voltage_mV'])


def half_time(hours, ratio, start_h, target):
    """Hours after start_h at which the ratio has covered half of the way from its value at start_h to target."""
    k0 = int(np.flatnonzero(hours == start_h)[0])
    y0 = ratio[k0]
    if abs(target - y0) < 1e-9:
        return None
    progress = (ratio[k0:] - y0) / (target - y0)
    k = np.flatnonzero(progress >= .5)
    if not len(k) or k[0] == 0:
        return None
    k = int(k[0])
    frac = (.5 - progress[k - 1]) / (progress[k] - progress[k - 1])
    return float(hours[k0 + k - 1] + frac * (hours[k0 + k] - hours[k0 + k - 1]) - start_h)


def block_summary(path):
    with open(path, encoding='utf8', newline='') as f:
        rows = list(csv.DictReader(f))
    done = [r for r in rows if r['status'] == 'completed']
    loss_branches = {'lossh00024', 'lossp75h00024'}
    for r in done:
        assert (r['tdp_loss_on'] == 'True') == (r['branch'] in loss_branches), r['folder']
        assert (int(r['tdp_loss_calls'] or 0) > 0) == (r['branch'] in loss_branches), r['folder']
    return dict(total=len(rows), completed=len(done), not_used=[r['folder'] for r in rows if r['status'] != 'completed'],
                by_branch={b: sum(r['branch'] == b for r in done) for b in SOURCES.values()},
                native_checks_max_abs=max(float(r['native_checks_max_abs']) for r in done),
                above_5e_5=[r['folder'] for r in done if int(r['native_checks_above_5e_5']) > 0],
                balance_not_pass=[r['folder'] for r in done if r['branched_balance_validation'] != 'pass'],
                wall_hours={b: sum(float(r['wall_seconds']) for r in done if r['branch'] == b) / 3600. for b in SOURCES.values()})


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    ref, out_dir = Path(args[0]), Path(args[1])
    bench = load_bench()
    data = {}
    for branch, label in SOURCES.items():
        hours, cols = read_history(ref / ('history_%s.csv' % label))
        data[branch] = dict(hours=hours, values=derived(cols))
    ctl = data['control']
    l50, ret = data['loss50'], data['return']
    assert ret['hours'][0] == RETURN_H and l50['hours'][0] == BRANCH_H
    cut = l50['hours'] < RETURN_H            # the return branch continues loss50: prefix it with loss50 up to the return hour
    ret_full = dict(hours=np.r_[l50['hours'][cut], ret['hours']],
                    values={k: np.r_[l50['values'][k][cut], ret['values'][k]] for k in ret['values']})
    series = {'loss50': l50, 'loss25': data['loss25'], 'return': ret_full}
    out = dict(experiment='Experiment 03: STMN2 under reduced TDP-43 production, and its return',
               note='scenario calculation of one parameter point (Kv7 2 nS, release gate), start = rest point of release 0.9.0 '
                    '(time label 2528 h); every number is branch / control at the same hour; not a human calibration',
               blocks=block_summary(ref / 'blocks.csv'),
               start_check=json.loads((ref / 'start_check.json').read_bytes())['branches'],
               rule_checks=json.loads((ref / 'rule_checks.json').read_bytes()),
               axon_link_sets={k: bench.LINK_SETS[k] for k in LINKS}, branches={})
    courses = []
    for name, d in series.items():
        hours = d['hours']
        k_ctl = np.searchsorted(ctl['hours'], hours)
        assert np.array_equal(ctl['hours'][k_ctl], hours), name
        ratio = {k: d['values'][k] / ctl['values'][k][k_ctl] for k in RATIO}
        absolute = {k: d['values'][k] for k in ('stmn2_cryptic', 'stmn2_cryptic_share', 'kcnq_delta_share', 'nuclear_share')}
        control_abs = {k: ctl['values'][k][k_ctl] for k in absolute}
        t_s = hours * 3600.                  # delivery link driven by the saved series, normalised by the control
        link = {}
        for key in LINKS:
            _, a_new, a_old, keep = bench.run_on_series(t_s, ratio['stmn2_mrna'], ratio['stmn2_body'], gate=1.0, **bench.LINK_SETS[key])
            assert keep.all()
            link[key] = a_new
            if key == 'base':
                link['old_proxy_recomputed'] = a_old
        _, a_gate, _, _ = bench.run_on_series(t_s, ratio['stmn2_mrna'], ratio['stmn2_body'], gate=0.5, **bench.LINK_SETS['base'])
        link['base_gate0p5'] = a_gate
        entry = dict(first_hour=int(hours[0]), last_hour=int(hours[-1]), table={}, half_time_h={})
        for hh in TABLE_H:
            k = np.flatnonzero(hours == hh)
            if not len(k):
                continue
            k = int(k[0])
            entry['table'][str(hh)] = dict({q: float(ratio[q][k]) for q in RATIO},
                                           **{q + '_pct': 100. * float(absolute[q][k]) for q in ('stmn2_cryptic_share', 'kcnq_delta_share')},
                                           **{q + '_control_pct': 100. * float(control_abs[q][k]) for q in ('stmn2_cryptic_share', 'kcnq_delta_share')},
                                           stmn2_cryptic_pool=float(absolute['stmn2_cryptic'][k]),
                                           stmn2_cryptic_pool_control=float(control_abs['stmn2_cryptic'][k]),
                                           stmn2_productive_pool_control=float(ctl['values']['stmn2_productive'][k_ctl][k]),
                                           **{'axon_link_' + q: float(link[q][k]) for q in link})
        final = {q: float(ratio[q][-1]) for q in RATIO}
        entry['final'] = final
        entry['day_change_at_end'] = {q: float(ratio[q][-1] - ratio[q][-25]) for q in RATIO}
        if name != 'return':
            for q in ('tdp_nuclear', 'stmn2_mrna', 'stmn2_body', 'stmn2_axon', 'regrowth'):
                entry['half_time_h'][q] = half_time(hours, ratio[q], BRANCH_H, final[q])
            for q in LINKS:
                entry['half_time_h']['axon_link_' + q] = half_time(hours, link[q], BRANCH_H, float(link[q][-1]))
        else:
            k_ret = int(np.flatnonzero(hours == RETURN_H)[0])
            entry['recovered_fraction'] = {}
            for after in (24, 72, 168, 336):
                k = np.flatnonzero(hours == RETURN_H + after)
                if not len(k):
                    continue
                k = int(k[0])
                entry['recovered_fraction'][str(after)] = dict(
                    {q: float(1. - (1. - ratio[q][k]) / (1. - ratio[q][k_ret])) for q in ('tdp_nuclear', 'stmn2_mrna', 'stmn2_body', 'stmn2_axon', 'regrowth')},
                    **{'axon_link_' + q: float(1. - (1. - link[q][k]) / (1. - link[q][k_ret])) for q in LINKS})
            for q in ('tdp_nuclear', 'stmn2_mrna', 'stmn2_body', 'stmn2_axon', 'regrowth'):
                entry['half_time_h'][q] = half_time(hours, ratio[q], RETURN_H, 1.0)
        entry['day_change_over_deficit'] = {q: (entry['day_change_at_end'][q] / (1. - final[q]) if abs(1. - final[q]) > 1e-6 else None)
                                            for q in ('tdp_nuclear', 'stmn2_mrna', 'stmn2_body', 'stmn2_axon', 'regrowth')}
        out['branches'][name] = entry
        for k, hh in enumerate(hours):
            courses.append(dict(branch=name, hours_after_2528h=int(hh), **{q: float(ratio[q][k]) for q in RATIO},
                                stmn2_cryptic_share=float(absolute['stmn2_cryptic_share'][k]),
                                kcnq_delta_share=float(absolute['kcnq_delta_share'][k]),
                                **{'axon_link_' + q: float(link[q][k]) for q in link}))
        d['ratio'], d['link'] = ratio, link
    # dose comparison at the last common hour of the two loss branches
    common = int(min(series['loss50']['hours'][-1], series['loss25']['hours'][-1]))
    k50 = int(np.flatnonzero(series['loss50']['hours'] == common)[0])
    k25 = int(np.flatnonzero(series['loss25']['hours'] == common)[0])
    out['dose'] = dict(hour=common, deficit={q: dict(loss50=float(1. - series['loss50']['ratio'][q][k50]),
                                                     loss25=float(1. - series['loss25']['ratio'][q][k25]),
                                                     ratio=float((1. - series['loss25']['ratio'][q][k25]) / (1. - series['loss50']['ratio'][q][k50])))
                                            for q in ('tdp_nuclear', 'tardbp_precursor', 'stmn2_productive', 'stmn2_mrna', 'stmn2_body', 'stmn2_axon', 'regrowth', 'kcnq_wt_soma')})
    # One-parameter check of the dose form: the module formula M = min(1/b, hill(z)) with its parameters,
    # z = z_control * (nuclear TDP-43, branch / control).  z_control is fitted on the last hour of loss50 and the
    # formula then predicts loss25.  The input of the module is taken as proportional to (TDP_U + TDP_P) * nuclear fraction.
    from scipy.optimize import brentq
    cap = 1. / bench.MODEL['basal_productive_fraction']
    form = lambda z: min(cap, float(bench.hill(z, bench.MODEL['tdp_half_relative'], bench.MODEL['tdp_hill'])))
    m_ctl = float(ctl['values']['stmn2_mrna'][-1])
    r50, m50 = float(series['loss50']['ratio']['tdp_nuclear'][-1]), float(series['loss50']['ratio']['stmn2_mrna'][-1])
    z_ctl = float(brentq(lambda z: form(z * r50) - m50 * m_ctl, .5, 3.))
    r25, m25 = float(series['loss25']['ratio']['tdp_nuclear'][-1]), float(series['loss25']['ratio']['stmn2_mrna'][-1])
    out['formula_check'] = dict(control_mrna_abs=m_ctl, cap=cap, control_at_cap=bool(abs(m_ctl - cap) < 1e-6),
                                z_control_fitted_on_loss50=z_ctl, formula_at_z_control=float(bench.hill(z_ctl, bench.MODEL['tdp_half_relative'], bench.MODEL['tdp_hill'])),
                                loss25_hour=int(series['loss25']['hours'][-1]), loss25_tdp_nuclear=r25,
                                loss25_mrna_observed=m25, loss25_mrna_predicted=form(z_ctl * r25) / m_ctl,
                                note='z_control > 1 with the control at the cap means that the first part of a TDP-43 loss does not change STMN2')
    out_dir.mkdir(parents=True, exist_ok=False)
    with open(out_dir / 'summary.json', 'x', encoding='utf8', newline='\n') as f:
        f.write(json.dumps(out, indent=1) + '\n')
    with open(out_dir / 'courses.csv', 'x', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(courses[0]), lineterminator='\n')
        w.writeheader()
        w.writerows({k: (repr(v) if isinstance(v, float) else v) for k, v in row.items()} for row in courses)
    lines = ['# Experiment 03: tables', '',
             'Model calculation at Kv7 2 nS from the rest point of release 0.9.0 (time label 2528 h); one parameter point. '
             'Ratios are branch / control at the same hour.  Axon with delivery link: separate link driven by the saved series '
             '(axon_delivery.py), path 4 h / 24 h / 96 h.', '']
    for name in series:
        lines += ['## ' + NAME[name], '',
                  '| Hour | Nuclear TDP-43 | Productive nuclear STMN2 RNA | Cryptic STMN2 RNA, pool (control / branch) | STMN2 mRNA | Protein in the cell body | Axon (column 12) | Axon with delivery link, path 4 h | path 24 h | path 96 h | Regrowth support index |',
                  '|---|---|---|---|---|---|---|---|---|---|---|']
        for hh, row in out['branches'][name]['table'].items():
            lines.append('| %s | %.4f | %.4f | %.3g / %.3g | %.4f | %.4f | %.4f | %.4f | %.4f | %.4f | %.4f |' % (
                hh, row['tdp_nuclear'], row['stmn2_productive'], row['stmn2_cryptic_pool_control'], row['stmn2_cryptic_pool'], row['stmn2_mrna'],
                row['stmn2_body'], row['stmn2_axon'], row['axon_link_base'], row['axon_link_slow'], row['axon_link_long'], row['regrowth']))
        lines.append('')
    with open(out_dir / 'tables.md', 'x', encoding='utf8', newline='\n') as f:
        f.write('\n'.join(lines))
    if '--no-figure' not in sys.argv:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        panels = [('tdp_nuclear', 'Nuclear TDP-43'), ('stmn2_mrna', 'STMN2 mRNA'), ('stmn2_body', 'STMN2 protein in the cell body'),
                  ('stmn2_axon', 'STMN2 in the axon')]
        fig, axes = plt.subplots(2, 2, figsize=(11, 7.4), dpi=150, sharex=True)
        for ax, (key, title) in zip(axes.ravel(), panels):
            ax.axhline(1., color=COLOR['control'], lw=2, label=NAME['control'])
            for name, d in series.items():
                ax.plot(d['hours'], d['ratio'][key], color=COLOR[name], lw=2, label=NAME[name])
                if key == 'stmn2_axon':
                    ax.plot(d['hours'], d['link']['slow'], color=COLOR[name], lw=1.4, ls='--')
            ax.set_title(title + (' (dashed: with the delivery link, path 24 h)' if key == 'stmn2_axon' else ''), fontsize=10, loc='left')
            ax.grid(True, color='#e6e6e6', lw=.6)
            for side in ('top', 'right'):
                ax.spines[side].set_visible(False)
            ax.set_ylabel('fraction of control')
        for ax in axes[1]:
            ax.set_xlabel('hours after the time label 2528 h')
        axes[0, 0].legend(frameon=False, fontsize=8.5, loc='center right')
        fig.suptitle('STMN2 under reduced TDP-43 production: model calculation, Kv7 2 nS, start = rest point of release 0.9.0',
                     fontsize=11, x=.01, ha='left')
        fig.tight_layout()
        with open(out_dir / 'figure.png', 'xb') as f:
            fig.savefig(f, format='png', metadata={'Software': None})
    print(json.dumps(dict(blocks=out['blocks'], dose=out['dose'], formula_check=out['formula_check'],
                          final={k: v['final'] for k, v in out['branches'].items()},
                          half={k: v['half_time_h'] for k, v in out['branches'].items()},
                          recovered=out['branches']['return'].get('recovered_fraction')), indent=1))


main()
