# Verification

Run `python -I -B -X utf8 tests/check_seeded_capture.py --output outputs/capture` for the [paired capture and restart check](../docs/RELEASE_0.11.0.md). The standard smoke test leaves this option off.

[Home](../README.md) · [Validation record](../docs/VALIDATION.md)

- `python -I -B -X utf8 verify_package.py` — hashes of every file against [provenance/package_manifest.json](../provenance/package_manifest.json), Python syntax, JSON, relative documentation links and a sensitive-pattern screen. Standard library only.
- `python -I -B -X utf8 tests/check_smoke.py OUTPUT` — checks the output of `run_rest.py smoke --smoke-seconds 3600` against `rest/verification_reference.npz`: start state, right-hand side at the start, state at the end of the pulse and right-hand side after its removal, for every branch present, within `abs(new-reference)/(1+abs(reference)) <= 3e-5`; every block must have passed its native checks.
- `run_rest.py rest` and `run_rest.py recovery` write their own verdicts (`verdict.json`) with the rest and recovery criteria of `rest/criteria.py`; exit code 2 means a criterion failed.
- Experiment 02 has a `check` command and [check_reproduction.py](../experiments/tdp43-kcnq2-threshold/check_reproduction.py); Experiments 03 and 04 have rule checks in their drivers and a shared [check_reproduction.py](../experiments/tdp43-stmn2-recovery/check_reproduction.py) (the same file in [Experiment 04](../experiments/tdp43-nuclear-leak/check_reproduction.py)). Each experiment records its partial fresh run in `reproduction.json`.

The [GitHub Actions workflow](../.github/workflows/verify.yml) runs `verify_package.py`, the one-hour smoke with its check and the 10 ms MN01.3 run on Linux, Windows and macOS. `run_mn013.py run` compares the core states with `results/mn013/start.json` and exits with an error above the same 3e-5 limit.

Never loosen a tolerance or regenerate a reference to make a check pass; a reference changes only when the owner decides that the model changed, with a record of the commit, platform and reason.
