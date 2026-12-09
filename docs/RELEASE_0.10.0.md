# Motoneuron 0.10.0 — one engine, an explicit experiment interface and Experiments 02–04

This release reorganises the package around the REST-FIX-005 engine of 0.9.0 and adds Experiments 02–04. The model equations and parameter values of REST-FIX-005 are unchanged; the checks below show that the new interface reproduces 0.9.0 bit for bit on the tested paths.

[Running guide](RUNNING.md) · [Resting-state commands](../rest/README.md) · [Experiment 02](../experiments/tdp43-kcnq2-threshold/README.md) · [Experiment 03](../experiments/tdp43-stmn2-recovery/README.md) · [Experiment 04](../experiments/tdp43-nuclear-leak/README.md) · [Validation](VALIDATION.md)

## What changed

- **One engine.** `engine/` is the `rest_runtime/` of 0.9.0. Its host file has five explicit edits that add four keyword arguments: `solver_extension` (solver settings and observation), `derivative_adjustment` (a rule on the derivative applied before the branched-transport step), `kcnq_current_off` and `nuclear_transport_adjustment` (a function that receives the parameter vector of the nuclear-transport block and returns the vector used in the call that computes that block; other uses of the vector are unchanged). Without them the host runs as in 0.9.0. The engine's source pin for the host function and the two configuration entries that record the host file hash are updated as reviewed changes ([rest/engine_changes.json](../rest/engine_changes.json), [rest/host_extension.json](../rest/host_extension.json)); the other six source pins are unchanged and still checked.
- **Explicit experiment interface.** `rest_model.py` replaces the run-time substitutions of 0.9.0. The 0.9.0 runner replaced five functions of the driver and the host (`append_substrates`, `options`, `verify_config`, `verify_solver_layout`, `configure_solver_kwargs`), read solver arguments by intercepting `solve_ivp` and reading the caller's local variables, and set the 600 s amino-acid exchange by overwriting a parameter by position after construction. Now the exchange time, the oxidant input, the Kv7 conductance and gate and a constant somatic current are build settings that enter the configuration; solver settings reach the host through `solver_extension`; states are addressed by unique names.
- **`run_rest.py`** keeps the scenarios and options of 0.9.0 (`inspect`, `smoke`, `rest`, `recovery`, `prepare`) on the new interface. `rest/verify.py` reads the glucose states by name.
- **Experiment 02** (TDP-43 production → KCNQ2 → firing threshold) with its driver on the new interface and its start state: the rest point of the release build at 2528 model hours, supplied in `experiments/tdp43-kcnq2-threshold/start/`. Its reference runs were recalculated from that state; the folder holds the compact reference, results, figures and a reproduction record.
- **Experiment 03** (STMN2 under reduced TDP-43 production ×0.5 and ×0.25, and the return of production after one week) and **Experiment 04** (passive leak of TDP-43 from the nucleus ×3 and ×10, through `nuclear_transport_adjustment`), from the same start state, each with driver, compact reference, results, figures and reproduction record. Both reuse the control and the ×0.5 branch of Experiment 02.
- **`tests/check_smoke.py`** compares a one-hour smoke output with `rest/verification_reference.npz`.
- **Removed:** the 0.8.0 six-topic engine (`runtime/`, `data/`, `run_model.py`, `run_demo.py`), code and records that run only through it (`motoneuron/`, `models/`, the 0.7.0/0.8.0 protocols and Experiment 01, the tests of those engines, the optional NEURON replay), and the results, stage notes and provenance of stages 0.3–0.8. All of it remains at the [v0.9.0 tag](https://github.com/osmirnoff02-cloud/motoneuron/tree/v0.9.0).
- The Apache-2.0 license and notice files of the code adapted from Blue Brain Project/EPFL now lie next to that code in `engine/data/`; [THIRD_PARTY_NOTICES.md](../THIRD_PARTY_NOTICES.md) points there.

Paths in records such as `parameters/registry.json`, `rest/source_provenance.json` and `rest/portability.json` keep their original form: `data/<component>/…` refers to `engine/data/<component>/…`, and `rest_runtime/…` to `engine/…`.

## Checks

| Check | Result |
| --- | --- |
| Right-hand side at 1520 h (control, +5 %, −5 %) against `rest/verification_reference.npz` | identical in all 4,727 components |
| Right-hand side at the Experiment 02 start state against the saved one | identical |
| Build with exchange 3600 s and 600 s | only `translation_substrates.AA_exchange_s` differs; baseline state identical |
| One-hour pulse, all three branches (`run_rest.py smoke --smoke-seconds 3600`) | pulse end and right-hand side after removal identical to the reference; 577 native checks passed in every block |
| 72 h rest 1448 → 1520 h (`run_rest.py rest`) | final state identical to `rest/checkpoint_1520h.json`; daily and pooled rest criteria passed; 45 min of computing |
| Experiment 02 driver, 60 s block with halved TDP-43 production at 2 nS, against the 0.9.0-based driver | right-hand sides, trajectory (82 × 4,727), 401 accepted steps, checkpoint, 577 native checks and 5,658 rule calls identical |
| Package without the 0.8.0 engine | model builds; nuclear-transport reader checks 4 of 4 passed |
| One-hour pulse, three branches, with the fifth host edit (`nuclear_transport_adjustment`) | identical to the reference, as above; 577 native checks passed in every block |
| Experiment 02, partial fresh run (build check, control 0–48 h, branch 24–48 h, threshold search at 24 h), engine with four host edits | history and both thresholds (11.794 and 9.317 pA) identical to the reference; all 36 stages identical bit for bit to the stages of the reference run |
| Experiment 02 with the five-edit engine (build check, control 0–24 h, threshold search at 24 h) | thresholds identical; all 34 stages identical bit for bit |
| Experiment 03, partial fresh run (rule checks, control 0–24 h, ×0.25 24–48 h, ×0.5 24–192 h, return 192–216 h) | history samples identical to the reference; all 15 stages identical bit for bit to the stages of the reference runs |
| Experiment 04, partial fresh run (leak checks ×1, ×3, ×10, control 0–24 h, leak ×10 24–48 h) | history samples identical to the references; leak checks agree; all 9 stages identical bit for bit |
| Public analyses of Experiments 03 and 04 against the analyses of the research project | all 938 and 2,014 numbers present in both identical |

All comparisons were run on Windows with the pinned environment. Details: [VALIDATION.md](VALIDATION.md).

## Limits

- **Not re-run with the new runner:** the complete preparation (`prepare`, days of computing) and the 28-day recovery (`recovery`). Their protocols are unchanged; the 0.9.0 release validation record describes their earlier checks.
- **The updated source pin** of the host function replaces the "independent cancellation check" that the engine's guard message asks for with three other checks: the edits are reversible to the 0.9.0 text, the pins of the exchange parts are unchanged, and the runs above are identical.
- `rest/criteria.py` still addresses a few states by position; it is unchanged from the accepted 0.9.0 analysis.
- **Reference runs of Experiments 02–04** were computed on release 0.9.0 with earlier drivers that applied the scenario settings by replacing functions of the frozen runtime at run time. The 0.10.0 drivers were checked against them on partial runs (table above); the full runs were not repeated with 0.10.0.
- **The 72 h rest** was run with the engine of four host edits; the fifth edit leaves the execution path unchanged when its keyword is not given, and the one-hour pulse with five edits is identical.
- Numerical reproducibility is not biological validation. Whole-model human calibration remains open.
