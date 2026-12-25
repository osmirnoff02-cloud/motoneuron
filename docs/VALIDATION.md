# Validation

[Home](../README.md) · [Running guide](RUNNING.md) · [Release 0.12.0](RELEASE_0.12.0.md) · [Release 0.10.0](RELEASE_0.10.0.md)

These records concern **numerical reproducibility**. Neither model is calibrated to human motor neurons.

## MN01.3 in release 0.12.0

| Check | How | Result |
| --- | --- | --- |
| Short run from fresh inputs | `run_mn013.py run`, 10 ms, native chloride, no current. macOS arm64, Python 3.12, `requirements-lock.txt`, 25 December 2026 | 4,727 core states. Maximum scaled difference from `results/mn013/start.json` 6.2 × 10⁻¹¹, limit 3 × 10⁻⁵. Native audit passed. Not bitwise identical |
| 72 h rest, ten profiles | Archived decisions of the research build | Passed. [Record](../results/mn013/checks.json) |
| 40 stimulus checks | Archived decisions of the research build | Passed |
| 28-day recovery, 30 branches | Archived decisions of the research build | Full criteria passed at day 28. Direct return failed at day 7 for −5% and at day 3 for +5% in all ten profiles |

The last three rows were not rerun from this package. It omits the prepared checkpoints and long trajectories they need. The short run does not test them, the −81 mV chloride background or the 20 pA current against a reference. The 20 additional molecular columns are reported without a reference comparison.

The [GitHub workflow](../.github/workflows/verify.yml) repeats the short run on Linux, Windows and macOS. For 0.12.0 as released it covered only the package check and the REST-FIX-005 one-hour pulse.

## REST-FIX-005 in release 0.10.0

Checks of the 0.10.1 fix are listed in [RELEASE_0.10.1.md](RELEASE_0.10.1.md#checks).

This section and those below list what was actually run for 0.10.0. It concerns **numerical reproducibility** of the REST-FIX-005 engine under the new interface, not biological validation or human calibration.

## Environment

Windows, Python 3.12 with the pinned dependencies (NumPy, SciPy and Numba versions of `requirements-lock.txt`), one core per run. The comparisons were made against files of the 0.9.0 release; bitwise identity is reported where it was observed. Across platforms the documented tolerance `abs(new-reference)/(1+abs(reference)) <= 3e-5` applies.

## Checks of the new interface

| Check | How | Result |
| --- | --- | --- |
| Right-hand side at 1520 h, three oxidant branches | new build vs `rest/verification_reference.npz` | 0 of 4,727 components differ |
| Exchange time as a build setting | builds with 3600 s and 600 s | only `translation_substrates.AA_exchange_s` differs; same baseline state |
| Checkpoint transfer | `rest/checkpoint_1448h.json`, `rest/checkpoint_1520h.json` into the 600 s build | accepted through `portability.json` and `engine_changes.json`; states unchanged |
| Kv7 build settings | 2 nS + 17.5 pA vs the construction of the 0.9.0-based Experiment 02 driver | identical options; native gate changes 5 configuration sections, gate −40/8 mV additionally two baseline gate columns and three dependent digests |
| Somatic current setting | any value | configuration and fingerprint unchanged |
| TDP-43 production rule | right-hand side with and without the rule | only `TARDBP_precursor_RNA` changes, by −2.3148148e-05 |
| Kv7 current off | right-hand side | 12 components change; soma dV/dt −0.93 → +17.78 mV/s at 2 nS |
| One-hour pulse, three branches | `run_rest.py smoke --smoke-seconds 3600` vs reference | pulse end and right-hand side after removal identical; 577 native checks passed per block |
| 72 h rest 1448 → 1520 h | `run_rest.py rest` | final state identical to `rest/checkpoint_1520h.json`; rest verdict passed (three days and pooled window); 916 + 816 + 990 s |
| Experiment 02, 60 s with the production rule at 2 nS | new driver vs the 0.9.0-based driver | right-hand sides, trajectory, 401 accepted steps, checkpoint, checks and 5,658 rule calls identical |
| Experiment 02 start state | right-hand side in the native build (0.05 nS) | identical to the saved one; soma dV/dt −4.1e-10 mV/s |
| Fifth host edit (`nuclear_transport_adjustment`) | `run_rest.py smoke --smoke-seconds 3600` with the five-edit engine vs reference | pulse end and right-hand side after removal identical in all three branches; 577 native checks passed per block |
| Leak keyword `nuclear_transport_adjustment` | right-hand side at the Experiment 02 start state with the passive TDP-43 permeability ×1, ×3 and ×10 (`leakrule:` commands of Experiment 04) | ×1 identical to no adjustment; ×3 and ×10 change only the free cytoplasmic and nuclear TDP-43 of the nuclear-transport block, its two passive TDP-43 counters and the nuclear share of intact TDP-43; the passive fluxes scale by the factor |
| Experiment 02, partial run | README short check with the 0.10.0 driver; `check_reproduction.py`; stage-by-stage comparison with the reference run | history (1,628 values) and thresholds identical; 36 stages identical (right-hand sides, trajectories, accepted steps, checkpoints, native checks, records); engine with four host edits |
| Experiment 02, five-edit engine | `check control:24 probe:ctl:24` | thresholds 11.794 / 9.317 pA as in the reference; 34 stages identical |
| Experiment 03, partial run | README short check plus ×0.5 to 192 h and the return to 216 h | 7,320 history values identical; rule checks agree; 15 stages identical; record labels differ only in the loss scale of stages with the rule off |
| Experiment 04, partial run | README short check | leak ×10 24–48 h and control 0–24 h identical to the references; leak checks agree; 9 stages identical |
| Public analyses of Experiments 03 and 04 | `analyze.py` on the compact references against the analyses of the research project | 938 and 2,014 numbers identical |
| Package without the 0.8.0 engine | `run_rest.py inspect`; `tools/nct_analyzers/tests.py --only 4,7,8,9` | model builds (configuration differs only by the install path of the morphometry file, which the transfer rules substitute); 4 of 4 checks passed |

## Not checked

- Complete preparation 0–1520 h and the 28-day recovery were not re-run with the new runner.
- Full runs of Experiments 02–04 were not repeated with the 0.10.0 drivers; their partial runs are listed above and in each `reproduction.json`.
- The 72 h rest and the 1520 h right-hand-side check were run with the four-edit engine; with five edits the one-hour pulse was repeated.
- Other platforms were not run for this release.

## Earlier records

Validation records of 0.1.0–0.8.0 are available at the [v0.9.0 tag](https://github.com/osmirnoff02-cloud/motoneuron/blob/v0.9.0/docs/VALIDATION.md). The 0.9.0 release validation of the resting state is in [rest/release_validation.json](../rest/release_validation.json).
