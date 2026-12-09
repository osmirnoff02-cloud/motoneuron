"""Experiments 03 and 04: compare a fresh partial or complete run with the bundled reference.

[claude] 2026-12-09, public name check_reproduction.py (the same file in experiments/tdp43-stmn2-recovery and
experiments/tdp43-nuclear-leak).

Usage: python -I -B -X utf8 check_reproduction.py REFERENCE NEW OUT.json

  REFERENCE  bundled compact reference (reference/ of this folder)
  NEW        compact reference of the fresh run, written by extract_reference.py
  OUT.json   new file with every comparison; exit code 0 if all pass, 2 otherwise.

Rules, fixed before the comparison:
  * history values, every reported column on every common whole hour of every branch present in NEW and in REFERENCE:
      abs(new - reference) / (1 + abs(reference)) <= 3e-5   (the rule of the 0.9.0 rest replay and of Experiment 02);
  * every completed history block of NEW passed its native checks (none above 5e-5, branched balance 'pass');
  * every branch of NEW that could be compared with its parent starts from the parent state (start_check.json);
  * rule checks present in both: the same changed columns, and for the loss rule the right-hand side within 1e-15 of
    the expected value, for the leak the nuclear and cytoplasmic shifts within 1e-6 of the expected shift.
At least one history value must be compared.  Bitwise equality is not required across platforms.  This is a check of
computational reproducibility only.
"""
import sys
import csv
import json
from pathlib import Path

HISTORY_LIMIT = 3e-5


def jread(path):
    return json.loads(Path(path).read_bytes())


def table(path):
    with open(path, encoding='utf8', newline='') as f:
        rows = list(csv.reader(f))
    return rows[0], {int(row[0]): [float(v) for v in row[1:]] for row in rows[1:]}


def main():
    reference, new, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    report = dict(history_limit=HISTORY_LIMIT, variants={})
    ok, compared = True, 0
    for tag_dir in sorted(d for d in new.iterdir() if d.is_dir()):
        ref_dir = reference / tag_dir.name
        assert ref_dir.is_dir(), 'variant not in the reference: ' + tag_dir.name
        entry = dict(history={}, blocks=[], start_check={}, rule_checks={})
        for path in sorted(tag_dir.glob('history_*.csv')):
            branch = path.stem[len('history_'):]
            if not (ref_dir / path.name).is_file():
                entry['history'][branch] = dict(compared=False, reason='branch not in this reference')
                continue
            names, fresh = table(path)
            ref_names, ref = table(ref_dir / path.name)
            assert names == ref_names
            hours = sorted(set(fresh) & set(ref))
            worst = dict(scaled=0., column=None, hour=None)
            for h in hours:
                for name, a, b in zip(names[1:], fresh[h], ref[h]):
                    scaled = abs(a - b) / (1. + abs(b))
                    if scaled > worst['scaled']:
                        worst.update(scaled=scaled, column=name, hour=h)
            bitwise = all(fresh[h] == ref[h] for h in hours)
            passed = bool(hours) and worst['scaled'] <= HISTORY_LIMIT
            ok &= passed
            compared += len(hours) * (len(names) - 1)
            entry['history'][branch] = dict(compared=True, common_hours=[hours[0], hours[-1]] if hours else None, hours=len(hours),
                                            columns=len(names) - 1, largest_scaled_difference=worst['scaled'],
                                            at=dict(column=worst['column'], hour=worst['hour']), bitwise_equal=bitwise, passed=passed)
        with open(tag_dir / 'blocks.csv', encoding='utf8', newline='') as f:
            for b in csv.DictReader(f):
                if b['status'] != 'completed':
                    continue
                passed = int(b['native_checks_above_5e_5']) == 0 and b['branched_balance_validation'] == 'pass'
                ok &= passed
                entry['blocks'].append(dict(folder=b['folder'], native_checks_max_abs=float(b['native_checks_max_abs']), passed=passed))
        for branch, s in jread(tag_dir / 'start_check.json')['branches'].items():
            passed = (not s['compared']) or s['max_abs_difference'] == 0.
            ok &= passed
            entry['start_check'][branch] = dict(s, passed=passed)
        ref_rules = jread(ref_dir / 'rule_checks.json')
        for stage, r in jread(tag_dir / 'rule_checks.json').items():
            if stage not in ref_rules:
                entry['rule_checks'][stage] = dict(compared=False, reason='not in this reference')
                continue
            q = ref_rules[stage]
            passed = r['changed_columns'] == q['changed_columns']
            if r['check'] == 'loss_rule_check':
                passed &= abs(r['difference_to_expected']) <= 1e-15
            else:
                if r['factor'] > 1.:
                    e = r['expected_nuclear_shift']
                    passed &= abs(r['nuclear_shift'] - e) <= 1e-6 * abs(e) and abs(r['cytoplasmic_shift'] + e) <= 1e-6 * abs(e)
                else:
                    passed &= bool(r['bitwise_equal'])
            ok &= passed
            entry['rule_checks'][stage] = dict(compared=True, changed_columns=r['changed_columns'], passed=bool(passed))
        report['variants'][tag_dir.name] = entry
    report.update(values_compared=compared, passed=bool(ok and compared > 0))
    with open(out, 'x', encoding='utf8', newline='\n') as f:
        f.write(json.dumps(report, indent=1) + '\n')
    print(json.dumps(report, indent=1))
    print('PASS' if report['passed'] else 'FAIL')
    sys.exit(0 if report['passed'] else 2)


main()
