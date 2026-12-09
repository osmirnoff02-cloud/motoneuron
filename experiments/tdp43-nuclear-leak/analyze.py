"""Experiment 04: tables and figure from the compact reference (TDP-43 leaves the nucleus through the pore).

[claude] 2026-12-09, public name experiments/tdp43-nuclear-leak/analyze.py.  Port of the research analysis of the leak
experiment (Experiment 02 session, start = rest point, 2026-12-08) to the compact references of this package.

Usage: python -I -B -X utf8 analyze.py REFERENCE BASE_REFERENCE OUT [--no-figure]

  REFERENCE       folder written by extract_reference.py for the leak branches (this folder: reference/g2_release)
  BASE_REFERENCE  reference of Experiment 03 with the control and the two production branches
                  (../tdp43-stmn2-recovery/reference/g2_release)
  OUT             new folder (must not exist): summary.json, tables.md, courses.csv, figure.png
The STMN2 module formula is read from ../tdp43-stmn2-recovery/axon_delivery.py.

Branches (hours after the time label 2528 h of the start state; all leave the control at 24 h):
  control  ctl             rest, 0-672 h
  leak3    leakx3h00024    passive pore permeability for TDP-43 x3 (index 17 of the nuclear-transport vector, 1e-5 1/s)
  leak10   leakx10h00024   x10
  loss50   lossh00024      gross TARDBP precursor transcription x0.5 (for comparison only)
  loss25   lossp75h00024   x0.25 (for comparison only)
TARDBP mRNA in the cytoplasm is state 50 (schema name effective_TDP_synthesis_capacity; the nucleus-ribosome block
writes the TARDBP mRNA derivative there).  Every quantity is divided by the control at the same hour, except the nuclear share of TDP-43, the share of KCNQ2 RNA
without exon 5 and the soma voltage, which are given as values.  Scenario calculation of one parameter point; not a
measurement and not a human calibration.
"""
import sys
import csv
import json
import importlib.util
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent / 'tdp43-stmn2-recovery' / 'axon_delivery.py'
BRANCH_H, END_H = 24, 672
SOURCES = {'control': ('base', 'ctl'), 'loss50': ('base', 'lossh00024'), 'loss25': ('base', 'lossp75h00024'),
           'leak3': ('own', 'leakx3h00024'), 'leak10': ('own', 'leakx10h00024')}
TABLE_H = (24, 25, 26, 27, 30, 36, 48, 72, 120, 168, 264, 360, 528, 672)
COLOR = {'control': '#257de0', 'leak3': '#f47230', 'leak10': '#00b894', 'loss50': '#8a8a8a', 'loss25': '#5a5a5a'}
NAME = {'control': 'control', 'leak3': 'leak x3', 'leak10': 'leak x10',
        'loss50': 'TDP-43 production x0.5', 'loss25': 'TDP-43 production x0.25'}
AGGREGATES = ('aggregate_fast_U', 'aggregate_fast_P', 'aggregate_fast_large_N', 'aggregate_fast_small_N',
              'aggregate_slow_U', 'aggregate_slow_P', 'aggregate_slow_large_N', 'aggregate_slow_small_N')
RATIO = ('tdp_total', 'tdp_nuclear', 'tdp_cytoplasmic', 'free_cytoplasmic', 'free_nuclear', 'importin_bound_c',
         'importin_bound_n', 'tardbp_precursor', 'tardbp_mature', 'tardbp_mrna', 'process_tdp', 'aggregates', 'aggregate_slow_u',
         'stmn2_precursor', 'stmn2_productive', 'stmn2_mrna', 'stmn2_body', 'stmn2_axon', 'regrowth', 'kcnq_wt_rna', 'kcnq_wt_soma')
ABSOLUTE = ('nuclear_share', 'stmn2_cryptic_share', 'kcnq_delta_share', 'soma_voltage')
MAIN = ('tdp_total', 'tdp_nuclear', 'tdp_cytoplasmic', 'tardbp_precursor', 'aggregates', 'stmn2_mrna', 'stmn2_body',
        'stmn2_axon', 'regrowth', 'kcnq_wt_soma')


def read_history(path):
    with open(path, encoding='utf8', newline='') as f:
        rows = list(csv.reader(f))
    names = rows[0][1:]
    hours = np.array([int(r[0]) for r in rows[1:]], float)
    values = np.array([[float(v) for v in r[1:]] for r in rows[1:]], float)
    keep = hours <= END_H
    return hours[keep], {n: values[keep, k] for k, n in enumerate(names)}


def derived(c):
    """Named readouts from the reported columns."""
    tot = c['TDP_U'] + c['TDP_P']
    share = c['nuclear_intact_TDP_fraction']
    return dict(tdp_total=tot, tdp_nuclear=tot * share, tdp_cytoplasmic=tot * (1. - share), nuclear_share=share,
                free_cytoplasmic=c['nct_TDP_c_uM_cyt_equiv'], free_nuclear=c['nct_TDP_n_uM_cyt_equiv'],
                importin_bound_c=c['nct_TDP_KPNA_KPNB1_c_uM_cyt_equiv'], importin_bound_n=c['nct_TDP_KPNA_KPNB1_n_uM_cyt_equiv'],
                tardbp_precursor=c['TARDBP_precursor_RNA'], tardbp_mature=c['TARDBP_nuclear_mature_RNA'],
                tardbp_mrna=c['effective_TDP_synthesis_capacity'],
                process_tdp=c['process_cytoplasmic_TDP43_intact'], aggregates=sum(c[n] for n in AGGREGATES),
                aggregate_slow_u=c['aggregate_slow_U'], stmn2_precursor=c['STMN2_precursor_RNA'],
                stmn2_productive=c['STMN2_nuclear_productive_RNA'], stmn2_cryptic=c['STMN2_cryptic_RNA'],
                stmn2_cryptic_share=c['STMN2_cryptic_RNA'] / (c['STMN2_nuclear_productive_RNA'] + c['STMN2_cryptic_RNA']),
                stmn2_mrna=c['STMN2_mRNA'], stmn2_body=c['STMN2_body_proxy'], stmn2_axon=c['STMN2_axon_proxy'],
                regrowth=c['regrowth_support_index'], kcnq_wt_rna=c['KCNQ_WT_RNA'],
                kcnq_delta_share=c['KCNQ_delta_RNA'] / (c['KCNQ_WT_RNA'] + c['KCNQ_delta_RNA']),
                kcnq_wt_soma=c['KCNQ_WT_soma_surface'], soma_voltage=c['soma_voltage_mV'])


def half_time(hours, y, start_h, target):
    """Hours after start_h at which y has covered half of the way from its value at start_h to target."""
    k0 = int(np.flatnonzero(hours == start_h)[0])
    y0 = y[k0]
    if abs(target - y0) < 1e-12:
        return None
    progress = (y[k0:] - y0) / (target - y0)
    k = np.flatnonzero(progress >= .5)
    if not len(k) or k[0] == 0:
        return None
    k = int(k[0])
    frac = (.5 - progress[k - 1]) / (progress[k] - progress[k - 1])
    return float(hours[k0 + k - 1] + frac * (hours[k0 + k] - hours[k0 + k - 1]) - start_h)


def blocks(paths):
    rows = []
    for p in paths:
        with open(p, encoding='utf8', newline='') as f:
            rows += list(csv.DictReader(f))
    labels = {label: name for name, (_, label) in SOURCES.items()}
    used = [r for r in rows if r['branch'] in labels and int(r['end_h']) <= END_H]
    for r in used:
        name = labels[r['branch']]
        assert r['status'] == 'completed' and float(r['native_checks_max_abs']) <= 5e-5, r['folder']
        assert int(r['native_checks_above_5e_5']) == 0 and r['branched_balance_validation'] == 'pass', r['folder']
        assert (r['tdp_loss_on'] == 'True') == name.startswith('loss'), r['folder']
        assert (r['tdp_leak_on'] == 'True') == name.startswith('leak'), r['folder']
        if name.startswith('leak'):
            assert float(r['tdp_leak_factor']) == float(name[4:]) and int(r['tdp_leak_calls']) > 0, r['folder']
    return dict(total=len(used), by_branch={b: sum(labels[r['branch']] == b for r in used) for b in SOURCES},
                native_checks_max_abs=max(float(r['native_checks_max_abs']) for r in used),
                leak_native_checks_max_abs=max(float(r['native_checks_max_abs']) for r in used if labels[r['branch']].startswith('leak')),
                leak_wall_hours={b: sum(float(r['wall_seconds']) for r in used if labels[r['branch']] == b) / 3600. for b in ('leak3', 'leak10')})


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    refs = dict(own=Path(args[0]), base=Path(args[1]))
    out_dir = Path(args[2])
    spec = importlib.util.spec_from_file_location('axon_delivery', BENCH)
    bench = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bench)
    data = {}
    for name, (where, label) in SOURCES.items():
        hours, cols = read_history(refs[where] / ('history_%s.csv' % label))
        assert hours[-1] == END_H, (name, hours[-1])
        data[name] = dict(hours=hours, values=derived(cols))
    ctl = data['control']
    start = {}
    for where in ('own', 'base'):
        for label, entry in json.loads((refs[where] / 'start_check.json').read_bytes())['branches'].items():
            start[label] = entry
    start_check = {name: start[label] for name, (_, label) in SOURCES.items() if name != 'control'}
    for name, entry in start_check.items():
        if name != 'return':
            assert entry['compared'] and entry['parent'] == 'ctl' and entry['hour'] == BRANCH_H, (name, entry)
    rules = json.loads((refs['own'] / 'rule_checks.json').read_bytes())
    out = dict(experiment='Experiment 04: TDP-43 leaves the nucleus through the pore',
               note='scenario calculation of one parameter point (Kv7 2 nS, release gate), start = rest point of release 0.9.0 '
                    '(time label 2528 h); passive pore permeability for TDP-43 only (index 17 of the nuclear-transport vector, '
                    '1e-5 1/s) x3 and x10 from 24 h; not a human calibration',
               start_check=start_check, rule_check=rules,
               blocks=blocks([refs['own'] / 'blocks.csv', refs['base'] / 'blocks.csv']),
               control_absolute={}, branches={})
    k24 = int(np.flatnonzero(ctl['hours'] == BRANCH_H)[0])
    out['control_absolute'] = {q: dict(h24=float(ctl['values'][q][k24]), h672=float(ctl['values'][q][-1])) for q in RATIO + ABSOLUTE}
    courses = []
    for name in ('leak3', 'leak10', 'loss50', 'loss25'):
        d = data[name]
        hours = d['hours']
        k_ctl = np.searchsorted(ctl['hours'], hours)
        assert np.array_equal(ctl['hours'][k_ctl], hours), name
        ratio = {k: d['values'][k] / ctl['values'][k][k_ctl] for k in RATIO}
        absolute = {k: d['values'][k] for k in ABSOLUTE}
        control_abs = {k: ctl['values'][k][k_ctl] for k in ABSOLUTE}
        entry = dict(first_hour=int(hours[0]), last_hour=int(hours[-1]), table={}, extremes={}, half_time_h={})
        for hh in TABLE_H:
            k = np.flatnonzero(hours == hh)
            if not len(k):
                continue
            k = int(k[0])
            entry['table'][str(hh)] = dict({q: float(ratio[q][k]) for q in RATIO},
                                           **{q: float(absolute[q][k]) for q in ABSOLUTE},
                                           **{q + '_control': float(control_abs[q][k]) for q in ABSOLUTE})
        entry['final'] = {q: float(ratio[q][-1]) for q in RATIO}
        entry['final_absolute'] = {q: float(absolute[q][-1]) for q in ABSOLUTE}
        entry['day_change_at_end'] = {q: float(ratio[q][-1] - ratio[q][-25]) for q in RATIO}
        entry['day_change_over_deficit'] = {q: (entry['day_change_at_end'][q] / (1. - entry['final'][q]) if abs(1. - entry['final'][q]) > 1e-6 else None)
                                            for q in MAIN}
        for q in MAIN:
            k_min, k_max = int(np.argmin(ratio[q])), int(np.argmax(ratio[q]))
            entry['extremes'][q] = dict(min=float(ratio[q][k_min]), min_hour=int(hours[k_min]),
                                        max=float(ratio[q][k_max]), max_hour=int(hours[k_max]))
            entry['half_time_h'][q] = half_time(hours, ratio[q], BRANCH_H, entry['final'][q])
        entry['half_time_h']['nuclear_share'] = half_time(hours, absolute['nuclear_share'] / control_abs['nuclear_share'], BRANCH_H,
                                                          float(absolute['nuclear_share'][-1] / control_abs['nuclear_share'][-1]))
        out['branches'][name] = entry
        for k, hh in enumerate(hours):
            courses.append(dict(branch=name, hours_after_2528h=int(hh), **{q: float(ratio[q][k]) for q in RATIO},
                                **{q: float(absolute[q][k]) for q in ABSOLUTE}, **{q + '_control': float(control_abs[q][k]) for q in ABSOLUTE}))
        d['ratio'], d['absolute'], d['control_abs'] = ratio, absolute, control_abs
    # STMN2 formula check: M = min(1/b, hill(z)), z = z_control x (nuclear TDP-43, branch / control).  z_control is
    # fitted on the last hour of loss50; the formula then predicts loss25 and both leak branches.  Done twice: nuclear
    # TDP-43 as (TDP_U + TDP_P) x nuclear fraction and as free nuclear TDP-43 of the nuclear-transport block.
    from scipy.optimize import brentq
    cap = 1. / bench.MODEL['basal_productive_fraction']
    form = lambda z: min(cap, float(bench.hill(z, bench.MODEL['tdp_half_relative'], bench.MODEL['tdp_hill'])))
    m_ctl = float(ctl['values']['stmn2_mrna'][-1])
    check = dict(control_mrna_abs=m_ctl, cap=cap, control_at_cap=bool(abs(m_ctl - cap) < 1e-6),
                 note='mRNA lags its input by about one day (tau 22 h); all branches are compared at 672 h, '
                      'where the leak branches still move slowly (see day_change_over_deficit)')
    for key in ('tdp_nuclear', 'free_nuclear'):
        r50, m50 = float(data['loss50']['ratio'][key][-1]), float(data['loss50']['ratio']['stmn2_mrna'][-1])
        z_ctl = float(brentq(lambda z: form(z * r50) - m50 * m_ctl, .5, 3.))
        pred = {}
        for name in ('loss25', 'leak3', 'leak10'):
            r, m = float(data[name]['ratio'][key][-1]), float(data[name]['ratio']['stmn2_mrna'][-1])
            pred[name] = dict(input_ratio=r, mrna_observed=m, mrna_predicted=form(z_ctl * r) / m_ctl,
                              deficit_observed=1. - m, deficit_predicted=1. - form(z_ctl * r) / m_ctl)
        check[key] = dict(z_control_fitted_on_loss50=z_ctl, loss50_input_ratio=r50, loss50_mrna=m50, predictions=pred)
    out['stmn2_formula_check'] = check
    out['deficit_per_nuclear_deficit_672h'] = {
        name: {q: (float((1. - data[name]['ratio'][q][-1]) / (1. - data[name]['ratio']['tdp_nuclear'][-1]))
                   if abs(1. - data[name]['ratio']['tdp_nuclear'][-1]) > 1e-9 else None)
               for q in ('stmn2_mrna', 'stmn2_body', 'regrowth', 'kcnq_wt_soma', 'tdp_cytoplasmic', 'tdp_total')}
        for name in ('leak3', 'leak10', 'loss50', 'loss25')}
    out_dir.mkdir(parents=True, exist_ok=False)
    with open(out_dir / 'summary.json', 'x', encoding='utf8', newline='\n') as f:
        f.write(json.dumps(out, indent=1) + '\n')
    with open(out_dir / 'courses.csv', 'x', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(courses[0]), lineterminator='\n')
        w.writeheader()
        w.writerows({k: (repr(v) if isinstance(v, float) else v) for k, v in row.items()} for row in courses)
    lines = ['# Experiment 04: tables', '',
             'Model calculation at Kv7 2 nS from the rest point of release 0.9.0 (time label 2528 h); one parameter point. '
             'Ratios are branch / control at the same hour; the nuclear share of TDP-43 and the share of KCNQ2 RNA without '
             'exon 5 are values (branch / control).', '']
    for name in ('leak3', 'leak10', 'loss50', 'loss25'):
        lines += ['## ' + NAME[name], '',
                  '| Hour | Nuclear share of TDP-43 | Nuclear TDP-43 | Cytoplasmic | Total | TARDBP precursor | Aggregates | STMN2 mRNA | STMN2 protein in the cell body | Axon | Regrowth support index | KCNQ2 channels on the soma | KCNQ2 RNA without exon 5, % |',
                  '|---|---|---|---|---|---|---|---|---|---|---|---|---|']
        for hh, row in out['branches'][name]['table'].items():
            lines.append('| %s | %.3f / %.3f | %.4f | %.4f | %.4f | %.4f | %.4f | %.4f | %.4f | %.4f | %.4f | %.4f | %.2f / %.2f |' % (
                hh, row['nuclear_share'], row['nuclear_share_control'], row['tdp_nuclear'], row['tdp_cytoplasmic'], row['tdp_total'],
                row['tardbp_precursor'], row['aggregates'], row['stmn2_mrna'], row['stmn2_body'], row['stmn2_axon'], row['regrowth'],
                row['kcnq_wt_soma'], 100. * row['kcnq_delta_share'], 100. * row['kcnq_delta_share_control']))
        lines.append('')
    with open(out_dir / 'tables.md', 'x', encoding='utf8', newline='\n') as f:
        f.write('\n'.join(lines))
    if '--no-figure' not in sys.argv:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        panels = [('nuclear_share', 'Nuclear share of TDP-43 (value)'), ('tdp_nuclear', 'Nuclear TDP-43'),
                  ('tdp_cytoplasmic', 'Cytoplasmic TDP-43'), ('tdp_total', 'Total TDP-43'),
                  ('stmn2_mrna', 'STMN2 mRNA'), ('kcnq_wt_soma', 'KCNQ2 channels on the soma')]
        fig, axes = plt.subplots(2, 3, figsize=(13.5, 7.4), dpi=150, sharex=True)
        for ax, (key, title) in zip(axes.ravel(), panels):
            if key == 'nuclear_share':
                ax.plot(ctl['hours'], ctl['values'][key], color=COLOR['control'], lw=2, label=NAME['control'])
            else:
                ax.axhline(1., color=COLOR['control'], lw=2, label=NAME['control'])
            for name in ('loss50', 'leak3', 'leak10'):
                d = data[name]
                y = d['absolute'][key] if key == 'nuclear_share' else d['ratio'][key]
                ax.plot(d['hours'], y, color=COLOR[name], lw=2 if name.startswith('leak') else 1.4,
                        ls='-' if name.startswith('leak') else '--', label=NAME[name])
            ax.set_title(title, fontsize=10, loc='left')
            ax.grid(True, color='#e6e6e6', lw=.6)
            for side in ('top', 'right'):
                ax.spines[side].set_visible(False)
            ax.set_ylabel('fraction' if key == 'nuclear_share' else 'fraction of control')
        for ax in axes[1]:
            ax.set_xlabel('hours after the time label 2528 h')
        axes[0, 0].legend(frameon=False, fontsize=8.5, loc='center right')
        fig.suptitle('TDP-43 leak from the nucleus through the pore (x3, x10 from 24 h) and production x0.5: model calculation, '
                     'Kv7 2 nS, start = rest point of release 0.9.0', fontsize=11, x=.01, ha='left')
        fig.tight_layout()
        with open(out_dir / 'figure.png', 'xb') as f:
            fig.savefig(f, format='png', metadata={'Software': None})
    print(json.dumps(dict(start_check=start_check, blocks=out['blocks'], formula=out['stmn2_formula_check'],
                          final={k: v['final'] for k, v in out['branches'].items()},
                          half={k: v['half_time_h'] for k, v in out['branches'].items()}), indent=1))


main()
