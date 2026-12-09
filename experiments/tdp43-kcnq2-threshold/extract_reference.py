"""Experiment 02: compact reference from the full output of run_experiment.py.

Usage: python -I -B -X utf8 extract_reference.py WORK OUT [--record-name NAME]

  WORK   folder with one folder per variant (TAG) written by run_experiment.py
  OUT    new folder (must not exist).  For every variant it receives
           history_control.csv, history_loss.csv   on-the-hour samples of the reported state columns
           blocks.csv                              one row per history block: status and native checks
           thresholds.json                         threshold searches with the checks of their runs
         and columns.json with the state index of every reported column.
  NAME   file name of the stage record, record.json by default (the historical runs of the reference wrote
         the same content under another name).

No model is loaded.  State columns are found by name in the column list saved with every trace: each reported name
must occur exactly once there (the schema has repeated names, none of them among the reported ones), and every
trace must carry the same column list as the first one read.
"""
import re
import sys
import csv
import json
from pathlib import Path

import numpy as np

T0_S = 9100800.0                                  # 2528 h, time of the start state
NAMES = ('TDP_U', 'TDP_P', 'effective_TDP_synthesis_capacity', 'STMN2_mRNA', 'STMN2_body_proxy', 'STMN2_axon_proxy',
         'soma_voltage_mV', 'process_voltage_mV', 'nuclear_intact_TDP_fraction', 'TARDBP_precursor_RNA',
         'TARDBP_nuclear_mature_RNA', 'STMN2_precursor_RNA', 'STMN2_nuclear_productive_RNA', 'STMN2_cryptic_RNA',
         'KCNQ_WT_RNA', 'KCNQ_delta_RNA', 'KCNQ_WT_soma_surface', 'KCNQ_WT_process_surface', 'KCNQ_delta_soma_surface',
         'KCNQ_delta_process_surface', 'KCNQ_soma_gate', 'KCNQ_process_gate')
SCHEMA = {}                                       # column list of the first trace read; index of every reported name


def resolve(names):
    """Indices of the reported names in a saved column list (in schema order); the list must equal the first one."""
    names = [str(n) for n in names]
    if not SCHEMA:
        index = {}
        for name in NAMES:
            hits = [i for i, n in enumerate(names) if n == name]
            assert len(hits) == 1, ('reported state name not unique or missing', name, hits)
            index[name] = hits[0]
        SCHEMA.update(columns=names, idx=sorted(index.values()), name_of={i: n for n, i in index.items()})
    assert names == SCHEMA['columns'], 'column list differs between traces'
    return SCHEMA['idx']
BLOCK = {'control': re.compile(r'^ctl-h(\d{5})-h(\d{5})$'), 'loss': re.compile(r'^lossh(\d{5})-h(\d{5})-h(\d{5})$')}


def jread(path):
    return json.loads(Path(path).read_bytes())


def history(tag_dir, branch, record_name):
    """On-the-hour samples of one branch and one row per block."""
    blocks = []
    for d in tag_dir.iterdir():
        m = BLOCK[branch].match(d.name)
        if m and d.is_dir():
            a, b = (int(m.group(1)), int(m.group(2))) if branch == 'control' else (int(m.group(2)), int(m.group(3)))
            blocks.append((a, b, d))
    blocks.sort()
    hours, states, rows = [], [], []
    prev_end = None
    for a, b, d in blocks:
        row = dict(branch=branch, folder=d.name, start_h=a, end_h=b)
        record_path = d / record_name
        if not record_path.is_file():
            rows.append(dict(row, status='no record (incomplete, not used)'))
            continue
        record = jread(record_path)
        row.update(status=record.get('status'))
        if record.get('status') != 'completed':
            rows.append(row)
            continue
        assert prev_end is None or a == prev_end, (d.name, prev_end)
        with np.load(d / 'trace.npz', allow_pickle=False) as f:
            idx = resolve(f['columns'])
            t = np.array(f['time_s'], float)
            s = np.array(f['state'][:, idx], float)
        assert abs(t[0] - (T0_S + 3600. * a)) < 1e-6 and abs(t[-1] - (T0_S + 3600. * b)) < 1e-6, (d.name, t[0], t[-1])
        h = (t - T0_S) / 3600.
        keep = np.abs(h - np.round(h)) < 1e-9
        if hours and abs(hours[-1][-1] - h[keep][0]) < 1e-9:
            keep[np.flatnonzero(keep)[0]] = False              # the block start repeats the end of the previous block
        hours.append(np.round(h[keep]))
        states.append(s[keep])
        prev_end = b
        checks_above = record.get('native_checks_above_5e_5')
        row.update(native_checks=record.get('native_checks'), native_checks_max_abs=record.get('native_checks_max_abs'),
                   native_checks_above_5e_5=len(checks_above) if checks_above is not None else None,
                   branched_balance_validation=record.get('branched_balance_validation'),
                   tdp_loss_on=record.get('tdp_loss_on'), tdp_loss_calls=record.get('tdp_loss_calls'),
                   rhs_calls=record.get('rhs_calls'), accepted_steps=record.get('accepted_steps'),
                   wall_seconds=record.get('wall_seconds'), checkpoint_sha256=record.get('checkpoint_sha256'))
        assert bool(record.get('tdp_loss_on')) == (branch == 'loss'), d.name
        assert ((record.get('tdp_loss_calls') or 0) > 0) == (branch == 'loss'), d.name
        rows.append(row)
    if not hours:
        return None, rows
    return (np.concatenate(hours), np.concatenate(states)), rows


def probe_checks(tag_dir, prefix, record_name):
    """Native checks of every run of one search (probes stopped at the first spike have none)."""
    worst, above, with_checks, runs = 0., [], 0, 0
    for d in sorted(tag_dir.glob(prefix + '-*')):
        if not d.name.startswith((prefix + '-pre', prefix + '-probe', prefix + '-confirm')):
            continue
        if not (d / record_name).is_file():
            continue
        record = jread(d / record_name)
        runs += 1
        if record.get('native_checks_max_abs') is not None:
            with_checks += 1
            worst = max(worst, float(record['native_checks_max_abs']))
            if record.get('native_checks_above_5e_5'):
                above.append(d.name)
    return dict(runs=runs, runs_with_native_checks=with_checks, native_checks_max_abs=worst, runs_above_5e_5=above)


def searches(tag_dir, record_name):
    out = []
    seen = set()
    for p in sorted(tag_dir.glob('search_*.json')):
        s = jread(p)
        m = re.match(r'^(ctl|lossh\d{5})-h(\d{5})$', s['prefix'])
        branch = 'control' if m.group(1) == 'ctl' else 'loss'
        hour = int(m.group(2))
        assert (branch, hour) not in seen, p.name
        seen.add((branch, hour))
        arms = {}
        for arm, name in (('control', 'channel_on'), ('block', 'kv7_current_off')):
            r = s['results'][arm]
            confirmation = r.get('confirmation', {})
            arms[name] = dict(bracket_pA=r.get('bracket_pA'), threshold_pA=r.get('rheobase_mid_pA'),
                              half_width_pA=r.get('half_width_pA'),
                              probes=[dict(current_pA=q['current_pA'], fired=q['fired']) for q in r['probes']],
                              confirmation=dict(current_pA=confirmation.get('current_pA'), spikes=confirmation.get('spikes'),
                                                native_checks_max_abs=confirmation.get('native_checks_max_abs'),
                                                native_checks_above_5e_5=len(confirmation.get('native_checks_above_5e_5') or {}),
                                                branched_balance_validation=confirmation.get('branched_balance_validation')))
        out.append(dict(branch=branch, hour=hour, tdp_loss=s['tdp_loss'], g_total_nS=s['g_total_nS'],
                        gate=dict(vhalf_mV=s['gate']['vhalf_mV'], slope_mV=s['gate']['slope_mV'],
                                  open_probability_ceiling=s['gate']['open_probability_ceiling']),
                        step_s=s['step_s'], rest_before_step_s=s['pre_s'], tolerance_pA=s['tolerance_pA'],
                        fingerprint=s['fingerprint'], state_before_rest=s['state'], arms=arms,
                        checks=probe_checks(tag_dir, s['prefix'], record_name)))
    return sorted(out, key=lambda r: (r['hour'], r['branch']))


def main():
    args = sys.argv[1:]
    record_name = 'record.json'
    if '--record-name' in args:
        k = args.index('--record-name')
        record_name = args[k + 1]
        del args[k:k + 2]
    work, out = Path(args[0]), Path(args[1])
    out.mkdir(parents=True, exist_ok=False)
    for tag_dir in sorted(d for d in work.iterdir() if d.is_dir()):
        if not any(BLOCK['control'].match(d.name) for d in tag_dir.iterdir()):
            continue
        target = out / tag_dir.name
        target.mkdir()
        rows = []
        for branch in ('control', 'loss'):
            data, block_rows = history(tag_dir, branch, record_name)
            rows += block_rows
            if data is None:
                continue
            with open(target / ('history_%s.csv' % branch), 'x', encoding='utf8', newline='') as f:
                w = csv.writer(f, lineterminator='\n')
                w.writerow(['hours_after_2528h'] + [SCHEMA['name_of'][i] for i in SCHEMA['idx']])
                for h, s in zip(*data):
                    w.writerow(['%d' % h] + [repr(float(v)) for v in s])
            print(tag_dir.name, branch, 'hours', int(data[0][0]), '-', int(data[0][-1]), 'rows', len(data[0]))
        keys = ['branch', 'folder', 'start_h', 'end_h', 'status', 'native_checks', 'native_checks_max_abs',
                'native_checks_above_5e_5', 'branched_balance_validation', 'tdp_loss_on', 'tdp_loss_calls', 'rhs_calls',
                'accepted_steps', 'wall_seconds', 'checkpoint_sha256']
        with open(target / 'blocks.csv', 'x', encoding='utf8', newline='') as f:
            w = csv.DictWriter(f, fieldnames=keys, lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
        found = searches(tag_dir, record_name)
        with open(target / 'thresholds.json', 'x', encoding='utf8', newline='\n') as f:
            f.write(json.dumps(found, indent=1) + '\n')
        print(tag_dir.name, 'blocks', len(rows), 'threshold searches', len(found))
    assert SCHEMA, 'no completed history block found'
    with open(out / 'columns.json', 'x', encoding='utf8', newline='\n') as f:
        f.write(json.dumps(dict(time_origin='hours after the 2528 h start state', time_origin_s=T0_S,
                                state_index={SCHEMA['name_of'][i]: i for i in SCHEMA['idx']}), indent=1) + '\n')


main()
