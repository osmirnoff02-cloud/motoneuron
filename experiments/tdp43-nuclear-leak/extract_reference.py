"""Experiments 03 and 04: compact reference from the full output of run_experiment.py.

[claude] 2026-12-09, public name extract_reference.py (the same file in experiments/tdp43-stmn2-recovery and
experiments/tdp43-nuclear-leak).

Usage: python -I -B -X utf8 extract_reference.py TAG_DIR [TAG_DIR ...] OUT [--write BRANCH,BRANCH,...]

  TAG_DIR  variant folder written by run_experiment.py (for example WORK/g2_release).  Several folders with the same
           name are merged (control and half production from the Experiment 02 run, the other branches from the
           Experiment 03 or 04 run); every branch and every rule check must come from one folder only.
  OUT      new folder (must not exist).  It receives a folder named like the TAG_DIRs with
             history_<branch>.csv   on-the-hour samples of the reported state columns for every branch found:
                                    control (ctl), half production from 24 h (lossh00024), quarter production
                                    (lossp75h00024), return of production at 192 h (returnh00024h00192), passive pore
                                    leak x3 and x10 from 24 h (leakx3h00024, leakx10h00024)
             blocks.csv             one row per history block: status, native checks and the rule that was on
             start_check.json       first state of each branch against the state of its parent branch at the hour it
                                    leaves it (all 4,727 states)
                                    and the parent blocks that a later run folder holds as copies
             rule_checks.json       right-hand-side checks of the loss rule (rule:SCALE) and of the leak (leakrule:F)
           and columns.json with the state index of every reported column.
  --write  write histories and block rows only for these branches (the others are read for the start check only);
           rule checks are written for the kinds of the written branches (loss rule for loss branches, leak check
           for leak branches).  Default: every branch found.

No model is loaded.  Every reported column is taken at a fixed state index and its name is asserted in the column list
saved with every trace (the schema repeats some names, so the index is the address and the name is the check); every
trace must carry the same column list as the first one read.  Blocks must join without gaps.  A block whose record says
the loss rule or the leak was on (or off) where its branch says otherwise stops the extraction.
"""
import re
import sys
import csv
import json
from pathlib import Path

import numpy as np

T0_S = 9100800.0                                  # 2528 h, time label of the start state
COLUMNS = {6: 'TDP_U', 7: 'TDP_P', 10: 'STMN2_mRNA', 11: 'STMN2_body_proxy', 12: 'STMN2_axon_proxy',
           13: 'regrowth_support_index', 50: 'effective_TDP_synthesis_capacity', 37: 'aggregate_fast_U', 38: 'aggregate_fast_P', 39: 'aggregate_fast_large_N',
           40: 'aggregate_fast_small_N', 41: 'aggregate_slow_U', 42: 'aggregate_slow_P', 43: 'aggregate_slow_large_N',
           44: 'aggregate_slow_small_N', 175: 'process_cytoplasmic_TDP43_intact', 185: 'soma_voltage_mV',
           320: 'nuclear_intact_TDP_fraction', 321: 'TARDBP_precursor_RNA', 322: 'TARDBP_nuclear_mature_RNA',
           323: 'STMN2_precursor_RNA', 324: 'STMN2_nuclear_productive_RNA', 325: 'STMN2_cryptic_RNA',
           342: 'KCNQ_WT_RNA', 343: 'KCNQ_delta_RNA', 346: 'KCNQ_WT_soma_surface',
           3360: 'nct_TDP_c_uM_cyt_equiv', 3361: 'nct_TDP_n_uM_cyt_equiv',
           3368: 'nct_TDP_KPNA_KPNB1_c_uM_cyt_equiv', 3369: 'nct_TDP_KPNA_KPNB1_n_uM_cyt_equiv'}
IDX = sorted(COLUMNS)
# branch label -> (block pattern, loss rule on, leak factor or None, parent branch, hour at which it leaves the parent)
BRANCHES = {'ctl': (re.compile(r'^ctl-h(\d{5})-h(\d{5})$'), False, None, None, None),
            'lossh00024': (re.compile(r'^lossh00024-h(\d{5})-h(\d{5})$'), True, None, 'ctl', 24),
            'lossp75h00024': (re.compile(r'^lossp75h00024-h(\d{5})-h(\d{5})$'), True, None, 'ctl', 24),
            'returnh00024h00192': (re.compile(r'^returnh00024h00192-h(\d{5})-h(\d{5})$'), False, None, 'lossh00024', 192),
            'leakx3h00024': (re.compile(r'^leakx3h00024-h(\d{5})-h(\d{5})$'), False, 3., 'ctl', 24),
            'leakx10h00024': (re.compile(r'^leakx10h00024-h(\d{5})-h(\d{5})$'), False, 10., 'ctl', 24)}
SCHEMA = []
RECORD = 'record.json'


def jread(path):
    return json.loads(Path(path).read_bytes())


def check_columns(names):
    names = [str(n) for n in names]
    if not SCHEMA:
        for i, n in COLUMNS.items():
            assert names[i] == n, ('reported column not at its index', i, n, names[i])
        SCHEMA.extend(names)
    assert names == SCHEMA, 'column list differs between traces'


def blocks_of(tag_dir, branch):
    pattern = BRANCHES[branch][0]
    found = []
    for d in tag_dir.iterdir():
        m = pattern.match(d.name)
        if m and d.is_dir():
            found.append((int(m.group(1)), int(m.group(2)), d))
    return sorted(found)


def history(tag_dir, branch):
    """On-the-hour samples, block rows, first full state and full state at the end of every block."""
    _, loss_on, leak, _, _ = BRANCHES[branch]
    hours, states, rows, ends, first, prev_end = [], [], [], {}, None, None
    for a, b, d in blocks_of(tag_dir, branch):
        row = dict(branch=branch, folder=d.name, start_h=a, end_h=b)
        if not (d / RECORD).is_file():
            rows.append(dict(row, status='no record (incomplete, not used)'))
            continue
        record = jread(d / RECORD)
        row.update(status=record.get('status'))
        if record.get('status') != 'completed':
            rows.append(row)
            continue
        assert prev_end is None or a == prev_end, (d.name, prev_end)
        with np.load(d / 'trace.npz', allow_pickle=False) as f:
            check_columns(f['columns'])
            t = np.array(f['time_s'], float)
            full = np.array(f['state'], float)
        assert abs(t[0] - (T0_S + 3600. * a)) < 1e-6 and abs(t[-1] - (T0_S + 3600. * b)) < 1e-6, (d.name, t[0], t[-1])
        if first is None:
            first = full[0].copy()
        ends[b] = full[-1].copy()
        h = (t - T0_S) / 3600.
        keep = np.abs(h - np.round(h)) < 1e-9
        if hours and abs(hours[-1][-1] - h[keep][0]) < 1e-9:
            keep[np.flatnonzero(keep)[0]] = False              # the block start repeats the end of the previous block
        hours.append(np.round(h[keep]))
        states.append(full[keep][:, IDX])
        prev_end = b
        above = record.get('native_checks_above_5e_5')
        row.update(native_checks=record.get('native_checks'), native_checks_max_abs=record.get('native_checks_max_abs'),
                   native_checks_above_5e_5=len(above) if above is not None else None,
                   branched_balance_validation=record.get('branched_balance_validation'),
                   tdp_loss_on=bool(record.get('tdp_loss_on')), tdp_loss_calls=record.get('tdp_loss_calls'),
                   tdp_leak_on=bool(record.get('tdp_leak_on')), tdp_leak_factor=record.get('tdp_leak_factor'),
                   tdp_leak_calls=record.get('tdp_leak_calls'), rhs_calls=record.get('rhs_calls'),
                   accepted_steps=record.get('accepted_steps'), wall_seconds=record.get('wall_seconds'),
                   checkpoint_sha256=record.get('checkpoint_sha256'))
        assert row['tdp_loss_on'] == loss_on and ((record.get('tdp_loss_calls') or 0) > 0) == loss_on, d.name
        assert row['tdp_leak_on'] == (leak is not None) and ((record.get('tdp_leak_calls') or 0) > 0) == (leak is not None), d.name
        if leak is not None:
            assert record.get('tdp_leak_factor') == leak, (d.name, record.get('tdp_leak_factor'))
        rows.append(row)
    if not hours:
        return None, rows
    return dict(hours=np.concatenate(hours), states=np.concatenate(states), first=first, ends=ends), rows


RULE_FIELDS = {'loss_rule_check.json': ('scale', 'changed_columns', 'bitwise_equal', 'state', 'rhs_without', 'rhs_with',
                                        'gross_transcription', 'expected_rhs_with', 'difference_to_expected', 'tdp_loss_calls'),
               'leak_rule_check.json': ('factor', 'native_passive_TDP_permeability_s_inv', 'allowed_columns', 'changed_columns',
                                        'bitwise_equal', 'passive_in', 'passive_out', 'net_passive_inward',
                                        'expected_nuclear_shift', 'nuclear_shift', 'cytoplasmic_shift', 'leak_calls')}


def rule_checks(tag_dirs):
    out = {}
    for tag_dir in tag_dirs:
        for name, fields in RULE_FIELDS.items():
            for p in sorted(tag_dir.glob('*/' + name)):
                stage = re.sub(r'-r\d+$', '', p.parent.name)
                r = jread(p)
                assert stage not in out, ('rule check found twice', stage)
                out[stage] = dict({k: r[k] for k in fields if k in r}, check=name[:-5])
    return out


def main():
    args = sys.argv[1:]
    write = None
    if '--write' in args:
        k = args.index('--write')
        write = args[k + 1].split(',')
        assert set(write) <= set(BRANCHES), write
        del args[k:k + 2]
    assert len(args) >= 2, 'give at least one variant folder and the output folder'
    tag_dirs, out = [Path(a) for a in args[:-1]], Path(args[-1])
    assert tag_dirs and len({d.name for d in tag_dirs}) == 1, 'give variant folders of the same name'
    target = out / tag_dirs[0].name
    target.mkdir(parents=True, exist_ok=False)
    data, rows, copies = {}, [], []
    for branch in BRANCHES:
        # a branch may also appear in a later run folder as copied parent blocks: the folder with most blocks is read,
        # and every block of the other folders must be the same block (same name and same checkpoint SHA-256)
        found = [(len(blocks_of(d, branch)), -k, d) for k, d in enumerate(tag_dirs)]
        found = [x for x in found if x[0]]
        if not found:
            continue
        tag_dir = max(found)[2]
        got, block_rows = history(tag_dir, branch)
        sha_of = {r['folder']: r.get('checkpoint_sha256') for r in block_rows}
        for _, _, other in found:
            if other is tag_dir:
                continue
            for _, _, d in blocks_of(other, branch):
                record = jread(d / RECORD)
                assert d.name in sha_of and record.get('checkpoint_sha256') == sha_of[d.name], ('different block', d)
                if write is None or branch in write:
                    copies.append(dict(branch=branch, folder=d.name, copy_in_argument=tag_dirs.index(other) + 1,
                                       read_from_argument=tag_dirs.index(tag_dir) + 1))
        if got is not None:
            data[branch] = got
        if write is not None and branch not in write:
            continue
        rows += block_rows
        if got is not None:
            with open(target / ('history_%s.csv' % branch), 'x', encoding='utf8', newline='') as f:
                w = csv.writer(f, lineterminator='\n')
                w.writerow(['hours_after_2528h'] + [COLUMNS[i] for i in IDX])
                for h, s in zip(got['hours'], got['states']):
                    w.writerow(['%d' % h] + [repr(float(v)) for v in s])
            print(branch, 'from', tag_dir, 'hours', int(got['hours'][0]), '-', int(got['hours'][-1]), 'rows', len(got['hours']))
    assert data, 'no completed history block found'
    keys = ['branch', 'folder', 'start_h', 'end_h', 'status', 'native_checks', 'native_checks_max_abs',
            'native_checks_above_5e_5', 'branched_balance_validation', 'tdp_loss_on', 'tdp_loss_calls', 'tdp_leak_on',
            'tdp_leak_factor', 'tdp_leak_calls', 'rhs_calls', 'accepted_steps', 'wall_seconds', 'checkpoint_sha256']
    with open(target / 'blocks.csv', 'x', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys, lineterminator='\n')
        w.writeheader()
        w.writerows([{k: r.get(k) for k in keys} for r in rows])
    start = {}
    for branch, got in data.items():
        parent, hour = BRANCHES[branch][3:]
        if parent is None or (write is not None and branch not in write):
            continue
        if parent not in data or hour not in data[parent]['ends']:
            start[branch] = dict(parent=parent, hour=hour, compared=False, reason='parent block not in the given folders')
            continue
        z = data[parent]['ends'][hour]
        start[branch] = dict(parent=parent, hour=hour, compared=True, first_hour=int(got['hours'][0]),
                             bitwise_equal=bool(np.array_equal(got['first'], z)),
                             max_abs_difference=float(np.max(np.abs(got['first'] - z))))
        assert int(got['hours'][0]) == hour, (branch, got['hours'][0])
    with open(target / 'start_check.json', 'x', encoding='utf8', newline='\n') as f:
        f.write(json.dumps(dict(branches=start, copied_parent_blocks=copies), indent=1) + '\n')
    rules = rule_checks(tag_dirs)
    if write is not None:
        kinds = {'loss_rule_check' if BRANCHES[b][1] else 'leak_rule_check' if BRANCHES[b][2] else None for b in write}
        rules = {k: v for k, v in rules.items() if v['check'] in kinds}
    with open(target / 'rule_checks.json', 'x', encoding='utf8', newline='\n') as f:
        f.write(json.dumps(rules, indent=1) + '\n')
    with open(out / 'columns.json', 'x', encoding='utf8', newline='\n') as f:
        f.write(json.dumps(dict(time_origin='hours after the time label 2528 h of the start state', time_origin_s=T0_S,
                                state_index={COLUMNS[i]: i for i in IDX}), indent=1) + '\n')
    print('blocks', len(rows), 'start checks', json.dumps(start), 'rule checks', sorted(rules))


main()
