"""Experiment 02: compare a fresh partial or complete run with the bundled reference.

Usage: python -I -B -X utf8 check_reproduction.py REFERENCE NEW OUT.json

  REFERENCE  bundled compact reference (experiments/tdp43-kcnq2-threshold/reference)
  NEW        compact reference of the fresh run, written by extract_reference.py
  OUT.json   new file with every comparison; exit code 0 if all pass, 2 otherwise.

Rules, fixed before the comparison:
  * history values, every reported column on every common whole hour of a branch present in NEW:
      abs(new - reference) / (1 + abs(reference)) <= 3e-5   (the rule of the 0.9.0 rest replay);
  * thresholds of every search present in NEW: abs(new - reference) <= 0.02 pA (the bracket width of the search),
    and the complete run at the firing bound gives the same number of spikes;
  * every completed history block of NEW passed its native checks (none above 5e-5, branched balance 'pass').
Bitwise equality is not required across platforms.  This is a check of computational reproducibility only.
"""
import sys
import csv
import json
from pathlib import Path

HISTORY_LIMIT = 3e-5
THRESHOLD_LIMIT_PA = .02


def jread(path):
    return json.loads(Path(path).read_bytes())


def table(path):
    with open(path, encoding='utf8', newline='') as f:
        rows = list(csv.reader(f))
    return rows[0], {int(row[0]): [float(v) for v in row[1:]] for row in rows[1:]}


def main():
    reference, new, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    report = dict(history_limit=HISTORY_LIMIT, threshold_limit_pA=THRESHOLD_LIMIT_PA, variants={})
    ok = True
    compared = 0
    for tag_dir in sorted(d for d in new.iterdir() if d.is_dir()):
        ref_dir = reference / tag_dir.name
        assert ref_dir.is_dir(), 'variant not in the reference: ' + tag_dir.name
        entry = dict(history={}, thresholds=[], blocks=[])
        for branch in ('control', 'loss'):
            path = tag_dir / ('history_%s.csv' % branch)
            if not path.is_file():
                continue
            names, fresh = table(path)
            ref_names, ref = table(ref_dir / path.name)
            assert names == ref_names
            hours = sorted(set(fresh) & set(ref))
            worst = dict(scaled=0., column=None, hour=None, relative=0.)
            for h in hours:
                for name, a, b in zip(names[1:], fresh[h], ref[h]):
                    scaled = abs(a - b) / (1. + abs(b))
                    relative = abs(a - b) / abs(b) if b != 0. else (0. if a == 0. else float('inf'))
                    worst['relative'] = max(worst['relative'], relative)
                    if scaled > worst['scaled']:
                        worst.update(scaled=scaled, column=name, hour=h)
            passed = bool(hours) and worst['scaled'] <= HISTORY_LIMIT
            ok &= passed
            compared += len(hours) * (len(names) - 1)
            entry['history'][branch] = dict(common_hours=[hours[0], hours[-1]] if hours else None, hours=len(hours),
                                            columns=len(names) - 1, largest_scaled_difference=worst['scaled'],
                                            at=dict(column=worst['column'], hour=worst['hour']),
                                            largest_relative_difference=worst['relative'], passed=passed)
        ref_thresholds = {(t['branch'], t['hour']): t for t in jread(ref_dir / 'thresholds.json')}
        for t in jread(tag_dir / 'thresholds.json'):
            r = ref_thresholds[(t['branch'], t['hour'])]
            row = dict(branch=t['branch'], hour=t['hour'])
            passed = True
            for arm in ('channel_on', 'kv7_current_off'):
                a, b = t['arms'][arm], r['arms'][arm]
                difference = abs(a['threshold_pA'] - b['threshold_pA'])
                same_spikes = a['confirmation']['spikes'] == b['confirmation']['spikes']
                row[arm] = dict(new_pA=a['threshold_pA'], reference_pA=b['threshold_pA'], difference_pA=difference,
                                spikes=[a['confirmation']['spikes'], b['confirmation']['spikes']])
                passed &= difference <= THRESHOLD_LIMIT_PA and same_spikes
            row['passed'] = bool(passed)
            ok &= passed
            entry['thresholds'].append(row)
        with open(tag_dir / 'blocks.csv', encoding='utf8', newline='') as f:
            for b in csv.DictReader(f):
                if b['status'] != 'completed':
                    continue
                passed = int(b['native_checks_above_5e_5']) == 0 and b['branched_balance_validation'] == 'pass'
                ok &= passed
                entry['blocks'].append(dict(folder=b['folder'], native_checks_max_abs=float(b['native_checks_max_abs']), passed=passed))
        report['variants'][tag_dir.name] = entry
    report.update(values_compared=compared, passed=bool(ok and compared > 0))
    with open(out, 'x', encoding='utf8', newline='\n') as f:
        f.write(json.dumps(report, indent=1) + '\n')
    print(json.dumps(report, indent=1))
    print('PASS' if report['passed'] else 'FAIL')
    sys.exit(0 if report['passed'] else 2)


main()
