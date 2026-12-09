"""Experiment 02: tables and figures from the compact reference.

Usage: python -I -B -X utf8 analyze.py REFERENCE OUT

  REFERENCE  folder written by extract_reference.py (the bundled one is experiments/tdp43-kcnq2-threshold/reference)
  OUT        new folder (must not exist); receives summary.json, tables.md and one PNG per variant.

Derived quantities:
  intact TDP-43            TDP_U + TDP_P
  nuclear intact TDP-43    (TDP_U + TDP_P) * nuclear_intact_TDP_fraction
  changed KCNQ2 RNA share  KCNQ_delta_RNA / (KCNQ_WT_RNA + KCNQ_delta_RNA)
  Kv7 part of threshold    threshold with the channel working minus threshold with the Kv7 current off
"""
import sys
import csv
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

COLOR = {'control': '#257de0', 'loss': '#f47230'}
NAME = {'control': 'control', 'loss': 'reduced TDP-43 production'}
TABLE_HOURS = (24, 48, 72, 168, 336, 504, 672)


def jread(path):
    return json.loads(Path(path).read_bytes())


def read_history(path):
    if not path.is_file():
        return None
    with open(path, encoding='utf8', newline='') as f:
        rows = list(csv.reader(f))
    names = rows[0]
    values = np.array([[float(v) for v in row] for row in rows[1:]])
    d = {name: values[:, k] for k, name in enumerate(names)}
    d['TDP_intact'] = d['TDP_U'] + d['TDP_P']
    d['TDP_nuclear_amount'] = d['TDP_intact'] * d['nuclear_intact_TDP_fraction']
    d['KCNQ_delta_RNA_share'] = d['KCNQ_delta_RNA'] / (d['KCNQ_WT_RNA'] + d['KCNQ_delta_RNA'])
    return d


def at_hour(d, h):
    k = np.flatnonzero(d['hours_after_2528h'] == h)
    return None if len(k) == 0 else {name: float(v[k[-1]]) for name, v in d.items()}


def read_blocks(path):
    with open(path, encoding='utf8', newline='') as f:
        return list(csv.DictReader(f))


def figure(tag, g, data, thresholds, path):
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True)
    panels = [('TDP_nuclear_amount', 'Nuclear intact TDP-43 (model units)', 1.),
              ('KCNQ_delta_RNA_share', 'KCNQ2 RNA without exon 5 (% of KCNQ2 RNA)', 100.),
              ('KCNQ_WT_soma_surface', 'Normal KCNQ2 channels on the soma surface\n(model units)', 1.)]
    for ax, (key, title, scale) in zip(axes.flat[:3], panels):
        for branch in ('control', 'loss'):
            d = data[branch]
            if d is not None:
                ax.plot(d['hours_after_2528h'], scale * d[key], color=COLOR[branch], lw=2, label=NAME[branch])
        ax.set_title(title, fontsize=10, loc='left')
    ax = axes.flat[3]
    for branch in ('control', 'loss'):
        found = sorted((t['hour'], t) for t in thresholds if t['branch'] == branch)
        if not found:
            continue
        hours = [h for h, _ in found]
        ax.plot(hours, [t['arms']['channel_on']['threshold_pA'] for _, t in found], color=COLOR[branch], lw=2, marker='o',
                ms=6, label=NAME[branch] + ', channel working')
        ax.plot(hours, [t['arms']['kv7_current_off']['threshold_pA'] for _, t in found], color=COLOR[branch], lw=2, ls='--',
                marker='s', ms=6, mfc='white', label=NAME[branch] + ', Kv7 current off')
    ax.set_title('Threshold: lowest 0.5 s current step giving a spike (pA)', fontsize=10, loc='left')
    ax.legend(fontsize=8, frameon=False)
    axes.flat[0].legend(fontsize=8, frameon=False)
    for ax in axes.flat:
        ax.grid(True, color='#e5e5e5', lw=.8)
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
    for ax in axes[1]:
        ax.set_xlabel('hours after the 2528 h rest state')
    fig.suptitle('Kv7 conductance %g nS: TDP-43 production halved from 24 h vs control (model calculation)' % g, fontsize=11)
    fig.tight_layout()
    with open(path, 'xb') as f:
        fig.savefig(f, format='png', dpi=130)
    plt.close(fig)


def main():
    reference, out = Path(sys.argv[1]), Path(sys.argv[2])
    out.mkdir(parents=True, exist_ok=False)
    summary = dict(experiment='tdp43-kcnq2-threshold', reference=reference.name, variants={})
    md = ['# Experiment 02: tables', '',
          'Model calculation on Motoneuron 0.9.0 from the 2528 h rest state; one parameter set per variant.', '']
    for tag_dir in sorted(d for d in reference.iterdir() if d.is_dir()):
        tag = tag_dir.name
        data = {branch: read_history(tag_dir / ('history_%s.csv' % branch)) for branch in ('control', 'loss')}
        thresholds = jread(tag_dir / 'thresholds.json')
        blocks = read_blocks(tag_dir / 'blocks.csv')
        g = thresholds[0]['g_total_nS'] if thresholds else float('nan')
        hours = [h for h in TABLE_HOURS if data['control'] is not None and at_hour(data['control'], h) is not None]
        rows = []
        for h in hours:
            c = at_hour(data['control'], h)
            l = at_hour(data['loss'], h) if data['loss'] is not None else None
            row = dict(hour=h, control=c, loss=l)
            if l is not None:
                row['loss_over_control'] = {k: (l[k] / c[k] if c[k] != 0 else None) for k in c if k != 'hours_after_2528h'}
                row['loss_minus_control'] = {k: l[k] - c[k] for k in c if k != 'hours_after_2528h'}
            rows.append(row)
        pairs = []
        for h in sorted({t['hour'] for t in thresholds}):
            c = next((t for t in thresholds if t['hour'] == h and t['branch'] == 'control'), None)
            l = next((t for t in thresholds if t['hour'] == h and t['branch'] == 'loss'), None)
            p = dict(hour=h)
            for name, t in (('control', c), ('loss', l)):
                if t:
                    on, off = t['arms']['channel_on'], t['arms']['kv7_current_off']
                    p[name] = dict(channel_on_pA=on['threshold_pA'], kv7_off_pA=off['threshold_pA'],
                                   half_width_pA=[on['half_width_pA'], off['half_width_pA']],
                                   kv7_part_pA=on['threshold_pA'] - off['threshold_pA'],
                                   confirmation_spikes=[on['confirmation']['spikes'], off['confirmation']['spikes']],
                                   native_checks_max_abs=t['checks']['native_checks_max_abs'],
                                   runs_above_5e_5=t['checks']['runs_above_5e_5'])
            if c and l:
                a, b = p['control'], p['loss']
                p.update(shift_channel_on_pA=b['channel_on_pA'] - a['channel_on_pA'],
                         shift_channel_on_percent=100. * (b['channel_on_pA'] - a['channel_on_pA']) / a['channel_on_pA'],
                         shift_kv7_off_pA=b['kv7_off_pA'] - a['kv7_off_pA'],
                         kv7_part_change_percent=100. * (b['kv7_part_pA'] - a['kv7_part_pA']) / a['kv7_part_pA'])
            pairs.append(p)
        checks = {}
        for branch in ('control', 'loss'):
            done = [b for b in blocks if b['branch'] == branch and b['status'] == 'completed']
            checks[branch] = dict(accepted_blocks=len(done), end_h=max((int(b['end_h']) for b in done), default=None),
                                  native_checks_max_abs=max((float(b['native_checks_max_abs']) for b in done), default=None),
                                  blocks_above_5e_5=[b['folder'] for b in done if int(b['native_checks_above_5e_5'])],
                                  branched_validation_failed=[b['folder'] for b in done if b['branched_balance_validation'] != 'pass'],
                                  not_used=[b['folder'] for b in blocks if b['branch'] == branch and b['status'] != 'completed'])
        png = out / ('course_%s.png' % tag)
        figure(tag, g, data, thresholds, png)
        summary['variants'][tag] = dict(g_total_nS=g, history_checks=checks, hours=rows, thresholds=pairs, figure=png.name)

        md += ['## %s (Kv7 conductance %g nS)' % (tag, g), '']
        for branch in ('control', 'loss'):
            k = checks[branch]
            md.append('- %s: %s accepted history blocks to %s h; largest native check %.2e; blocks above 5e-5: %s; not used: %s'
                      % (NAME[branch], k['accepted_blocks'], k['end_h'], k['native_checks_max_abs'] or 0.,
                         k['blocks_above_5e_5'] or 'none', k['not_used'] or 'none'))
        md += ['', '| Hour | Nuclear TDP-43, loss/control | Intact TDP-43, loss/control | Nuclear share, control / loss '
               '| KCNQ2 RNA without exon 5, control % / loss % | Normal soma channels, loss/control | STMN2 mRNA, loss/control '
               '| Soma voltage, loss − control, mV |', '|---|---|---|---|---|---|---|---|']
        for r in rows:
            if r['loss'] is None:
                continue
            c, l, q = r['control'], r['loss'], r['loss_over_control']
            md.append('| %d | %.4f | %.4f | %.4f / %.4f | %.2f / %.2f | %.4f | %.4f | %+.4f |' % (
                r['hour'], q['TDP_nuclear_amount'], q['TDP_intact'], c['nuclear_intact_TDP_fraction'],
                l['nuclear_intact_TDP_fraction'], 100 * c['KCNQ_delta_RNA_share'], 100 * l['KCNQ_delta_RNA_share'],
                q['KCNQ_WT_soma_surface'], q['STMN2_mRNA'], r['loss_minus_control']['soma_voltage_mV']))
        md += ['', '| Hour | Control: channel working / Kv7 off, pA | Loss: channel working / Kv7 off, pA '
               '| Loss − control, channel working | Kv7 part, control / loss, pA | Largest check |', '|---|---|---|---|---|---|']
        for p in pairs:
            c, l = p.get('control'), p.get('loss')
            fmt = lambda x: '%.3f / %.3f' % (x['channel_on_pA'], x['kv7_off_pA']) if x else '—'
            diff = '%+.3f pA (%+.2f %%)' % (p['shift_channel_on_pA'], p['shift_channel_on_percent']) if c and l else '—'
            part = '%.3f / %.3f' % (c['kv7_part_pA'], l['kv7_part_pA']) if c and l else ('%.3f / —' % c['kv7_part_pA'] if c else '—')
            worst = max(x['native_checks_max_abs'] for x in (c, l) if x)
            md.append('| %d | %s | %s | %s | %s | %.1e |' % (p['hour'], fmt(c), fmt(l), diff, part, worst))
        md += ['', 'Figure: `%s`.' % png.name, '']
    with open(out / 'summary.json', 'x', encoding='utf8', newline='\n') as f:
        f.write(json.dumps(summary, indent=1) + '\n')
    with open(out / 'tables.md', 'x', encoding='utf8', newline='\n') as f:
        f.write('\n'.join(md) + '\n')
    print('\n'.join(md))


main()
