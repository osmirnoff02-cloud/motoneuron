"""Check a `run_rest.py smoke --smoke-seconds 3600` output against the release reference.

Usage (from the repository root):
    python -I -B -X utf8 tests/check_smoke.py outputs/pulse-smoke [--report outputs/pulse-smoke-check.json]

Reference: rest/verification_reference.npz, the one-hour +-5 % oxidant pulse and the right-hand side 120 s after its
removal, starting from rest/checkpoint_1520h.json.  Agreement is required within
abs(new - reference) / (1 + abs(reference)) <= 3e-5 for every state; bitwise equality is reported but not required,
because results can differ in the last digits between platforms.  Every block must have passed its native checks.
Exit code 0 = pass, 1 = fail.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
TOLERANCE = 3e-5
PULSE_S = 3600.


def read(path):
    return json.loads(Path(path).read_bytes())


def scaled(new, ref):
    return float(np.max(np.abs(new - ref) / (1. + np.abs(ref))))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('output', type=Path)
    p.add_argument('--report', type=Path, help='write the report to this new file')
    a = p.parse_args()
    run = a.output
    with np.load(ROOT / 'rest/verification_reference.npz', allow_pickle=False) as f:
        ref = {k: f[k] for k in f.files}
    start = read(run / 'initial_checkpoint.json')
    published = read(ROOT / 'rest/checkpoint_1520h.json')
    report = dict(output=str(run), tolerance=TOLERANCE,
                  start_state_equals_checkpoint_1520h=bool(np.array_equal(np.asarray(start['state']), np.asarray(published['state']))),
                  cases={})
    errors = [] if report['start_state_equals_checkpoint_1520h'] else ['start state differs from rest/checkpoint_1520h.json']
    for case in ('control', 'plus', 'minus'):
        folder = run / case
        if not folder.is_dir():
            continue
        pulse, withdrawal = folder / 'pulse', folder / 'withdrawal'
        end_cp = read(pulse / 'checkpoint.json')
        duration = float(end_cp['time_s']) - float(start['time_s'])
        if abs(duration - PULSE_S) > 1e-9:
            errors.append(f'{case}: pulse lasted {duration:g} s; the reference is for {PULSE_S:g} s (use --smoke-seconds 3600)')
            continue
        with np.load(pulse / 'initial_rhs.npz', allow_pickle=False) as f:
            p_rhs = f['rhs']
        with np.load(withdrawal / 'initial_rhs.npz', allow_pickle=False) as f:
            w_state, w_rhs = f['state'], f['rhs']
        end = np.asarray(end_cp['state'])
        r = {}
        for name, new, key in (('initial_rhs', p_rhs, case + '_initial_rhs'), ('pulse_end', end, case + '_pulse_end'),
                               ('withdrawal_rhs', w_rhs, case + '_withdrawal_rhs')):
            r[name] = dict(max_scaled_error=scaled(new, ref[key]), bitwise=bool(np.array_equal(new, ref[key])))
            if not r[name]['max_scaled_error'] <= TOLERANCE:
                errors.append(f'{case}: {name} differs from the reference by {r[name]["max_scaled_error"]:.3g}')
        r['withdrawal_starts_at_pulse_end'] = bool(np.array_equal(w_state, end))
        if not r['withdrawal_starts_at_pulse_end']:
            errors.append(f'{case}: withdrawal does not start from the pulse end state')
        for part, folder_part in (('pulse', pulse), ('withdrawal', withdrawal)):
            done = read(folder_part / 'completed.json')
            r[part] = dict(native_checks=done.get('native_checks'), checks_passed=done.get('checks_passed'),
                           wall_seconds=done.get('wall_seconds'))
            if done.get('checks_passed') is not True:
                errors.append(f'{case}: native checks of the {part} block did not pass')
        report['cases'][case] = r
    if not report['cases']:
        errors.append('no case folders (control, plus, minus) in the output')
    report['errors'] = errors
    report['passed'] = not errors
    text = json.dumps(report, indent=2) + '\n'
    if a.report:
        with open(a.report, 'x', encoding='utf-8') as f:
            f.write(text)
    sys.stdout.write(text)
    sys.exit(0 if report['passed'] else 1)


if __name__ == '__main__':
    main()
