# Motoneuron 0.10.1 — the engine builds on other computers

This release fixes the build of the REST-FIX-005 engine on computers whose processor or BLAS/numpy kernels differ from the reference machine, and adds a short description of the experiments to the main README. Model equations, parameter values, checkpoints and the references of Experiments 02–04 are unchanged. On the reference machine every checked result is identical bit for bit to 0.10.0.

[Running guide](RUNNING.md) · [Resting-state commands](../rest/README.md) · [Release notes 0.10.0](RELEASE_0.10.0.md) · [Validation](VALIDATION.md)

## What was wrong

The GitHub workflow of 0.10.0 failed on Linux, Windows and macOS at the first model step, `run_rest.py inspect`, with `ValueError: REST-FIX-003 changed the solved block reference: k_damage_s`.

The build solves some reference values numerically. These include the resting reference of the mitochondrial renewal module (`scipy.optimize.root`, tolerance 1e-13), the RNA initialization, and the baseline state derived from them. Their last digits depend on the processor and on the BLAS/numpy kernels.

Two checks required exact equality with the values sealed on the reference machine:

- the REST-FIX-003 check of the solved block reference in `engine/data/2026-12-01-rest-equilibrium/run_rest_fix.py`;
- `rest_model.port_checkpoint`, which moves the release checkpoints (1448 h, 1520 h, and the 2528 h start state of Experiments 02–04) to the build.

The first check was already present, unchanged, in the `rest_runtime/` of 0.9.0; the 0.9.0 workflow did not build that engine.

The failure was reproduced on the reference machine by forcing older kernels (`OPENBLAS_CORETYPE=Sandybridge`, `NPY_DISABLE_CPU_FEATURES=X86_V3`). Compared with the sealed values:

- 139 numbers of the configuration changed in their last digits, by at most 4.6e-12 relative;
- 371 of the 4,727 baseline values changed, by at most 7.1e-13 relative;
- four solver residuals of order 1e-13 changed by up to a factor of two;
- three digests of the baseline host state changed with the baseline.

## What changed

- **`engine/data/2026-12-01-rest-equilibrium/run_rest_fix.py`** compares the solved block reference with the sealed values within 1e-9 relative (`REFERENCE_RTOL`) instead of exactly.
- **`rest_model.port_checkpoint`** accepts rounding-level differences:
  - numbers must agree within 1e-9 relative (`PORT_RTOL`);
  - the four solver residuals (`SOLVER_RESIDUALS`) need only stay below 1e-9 (`PORT_RESIDUAL`);
  - when the baseline moved within the tolerance, the three baseline digests (`BASELINE_DIGESTS`) follow the build and the checkpoint takes the baseline of the build;
  - every state value of the checkpoint is preserved;
  - the optional argument `record` returns what was found;
  - on the reference machine nothing differs and the port is the same as in 0.10.0.
- **`run_rest.py`** writes `port_record.json` in every run that starts from a release checkpoint (`smoke`, `rest`, `recovery`). `prepare` compares the fresh initial state with `rest/initial_rhs.npz` within 1e-9 and reports `fresh_initial_state_max_relative` in its verdict.
- **README:** the experiments section follows the research workflow and gives, for Experiments 02–04, what is changed and the main result, with links.

The tolerance of 1e-9 is about 200 times the largest difference measured with the forced older kernels. Other processors, in particular ARM, may differ by more; the GitHub workflow checks Linux, Windows and macOS.

## Checks

| Check | Result |
| --- | --- |
| `run_rest.py inspect`, `smoke --smoke-seconds 3600` (three branches) and `tests/check_smoke.py`, reference machine | port exact (`port_record.json`: `exact` true); right-hand side at the start, pulse end and right-hand side after withdrawal identical bit for bit to `rest/verification_reference.npz` in all three branches; 577 native checks passed in every block |
| The same with forced older kernels | build passes; port accepts 139 configuration numbers and the baseline within the tolerance (largest 4.6e-12 and 7.1e-13 relative); largest scaled difference to the reference 2.6e-8, tolerance 3e-5; 577 native checks passed in every block; about 7 minutes in all |
| Experiment 02 `check` stage at 0.05 nS (the Kv7 conductance of the release build), reference machine | right-hand side at the start state identical bit for bit to the saved one; production rule check exact |
| The same with forced older kernels | start state ported; right-hand side differs in 121 components by at most 2.9e-11 (absolute); production rule check exact |
| `verify_package.py` | all files of the manifest present and unchanged, no errors |

All runs used Windows and the pinned environment. The GitHub workflow runs the package check, the build, the one-hour pulse and `tests/check_smoke.py` on Linux, Windows and macOS. Its result for this release is shown with the GitHub release.

## Limits

- **Bit-for-bit reproduction is machine-specific.** It holds only on the reference machine. Elsewhere, results agree within the tolerances of the checks: `tests/check_smoke.py` and the `check_reproduction.py` of each experiment use `abs(new − ref) / (1 + abs(ref)) ≤ 3e-5`.
- **Older kernels are only a stand-in.** Forcing them on one machine imitates another processor; other architectures were checked only by the GitHub workflow.
- **Long runs were not repeated for 0.10.1.** This covers the 72-hour rest, the 28-day recovery and the full runs of the experiments. The changed code acts only when a release checkpoint is moved to the build and at the start of `prepare`.
- **Biological validity is unchanged.** As in 0.10.0, these checks establish numerical reproducibility only; the model is not calibrated against human motor neurons.
