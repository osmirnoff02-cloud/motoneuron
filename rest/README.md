# Run the resting-state experiment — REST-FIX-005

For the separate MN01.3 research build see the [ten-profile results and criteria](../docs/RELEASE_0.12.0.md). This page describes the earlier executable protocol.

This is the executable resting-state configuration of **Motoneuron**, first distributed with 0.9.0. It has 4,727 states, Yellen energy settings, Fornasiero turnover, and the N1A0G0 resource configuration. Use `run_rest.py` for these experiments; it runs on the experiment interface `rest_model.py` and the engine in `engine/` ([running guide](../docs/RUNNING.md)).

**Effective somatic amino-acid exchange time: 600 s. Amino-acid recovery yield: 0.900.** Since 0.10.0 the exchange time is a build setting (`rest_model.BuildSettings.aa_exchange_s`) that enters the configuration before construction and applies to native somatic import and export; other exchange pathways retain their own settings. The supplied checkpoints were recorded with the nominal 3600 s configuration; `rest_model.port_checkpoint` moves them to the 600 s build, where exactly one configuration entry (`translation_substrates.AA_exchange_s`) differs and the baseline state is identical. In 0.9.0 the runner instead overwrote the value after construction; both ways give identical results bit for bit (see [validation](../docs/VALIDATION.md)).

[Main README](../README.md) · [Results and figures](../results/rest-plateau/README.md) · [Release notes](../docs/RELEASE_0.10.1.md)

## Installation

Use a fresh checkout or the release archive, Python **3.12.10**, and the pinned dependencies. The tested numerical environment is NumPy 2.5.4, SciPy 1.18.1 and Numba 0.68.0. No NEURON installation is needed for this SciPy/Numba engine.

```bash
python -m venv .venv
# Linux/macOS: source .venv/bin/activate
# Windows PowerShell: .\.venv\Scripts\Activate.ps1
python -m pip install -r requirements-lock.txt
python -I -B -X utf8 verify_package.py
```

Run the following commands from the repository root. Compilation and model construction can take several minutes. Use a new output directory for each invocation. An interrupted output directory is retained; the initial published checkpoints remain unchanged.

## 1. Recalculate the accepted rest window

```bash
python -I -B -X utf8 run_rest.py rest --output outputs/rest-1448-1520
```

The command starts from the supplied **1448 h** checkpoint, computes three consecutive 24-hour blocks, and evaluates each day and the pooled **72-hour** window. It writes full trajectories, checkpoints, complete initial/final right-hand sides, effective protocols, solver diagnostics, 577 native balance checks per block, compiled-kernel counts, file hashes, `verdict.json`, `readouts.csv`, and `readouts.png`.

Expected outcome: **PASS**. The plots and CSV contain intracellular and extracellular glucose and mitochondrial capacity for the **soma, process and terminal**. Historical endpoints are approximately 0.98376721, 0.98366257 and 0.98368490 of reference capacity, respectively. Process intracellular/extracellular glucose are approximately 825.408/913.469 µM. Compare trajectories using `abs(new-reference)/(1+abs(reference)) <= 3e-5`; bitwise equality is not required across platforms.

The original final strict day took about **9.6 minutes**, suggesting approximately **30 minutes plus compilation** for these three days on that machine without competing jobs. With 0.10.0 the three days took **45 minutes** (916, 816 and 990 s) on one Windows desktop core, and the final state was identical to `checkpoint_1520h.json`. CPU load and numerical-library/platform differences can increase this substantially. The release verification record reports the 0.9.0 fresh-run time.

![Fresh 1448–1520 h replay: capacity and glucose in all three compartments](fresh_rest_readouts.png)

[Fresh readout CSV](fresh_rest_readouts.csv) · [Measured execution times and numerical comparisons](release_validation.json). This figure is generated from the newly integrated public-runtime trajectory.

## 2. Apply and remove a small oxidative perturbation

```bash
python -I -B -X utf8 run_rest.py recovery --days 28 --output outputs/recovery-28d
```

This computes three branches from the same supplied **1520 h** checkpoint: control (oxidant multiplier 1.00), +5% (1.05), and −5% (0.95). Only the oxidant input changes for one hour; all branches then use 1.00. The default command runs the branches sequentially, saves each daily continuation, and assesses the matched responses and final resting windows. Expected outcome at day 28: **PASS**. The historical full criteria first passed at day 26; the slowest capacity difference had declined by at least 90% at 25.75 days.

Allow roughly **14 hours plus compilation** for 84 recovery-day integrations if they cost as much as the historical final rest day. This is a planning estimate, not a measured fresh 28-day runtime. The complete recovery series was checked from its original saved trajectories; see the release notes for the scope of fresh execution tests. A three-day run (`--days 3`) is valid but is expected to **FAIL the recovery criterion** because slow capacity recovery is incomplete. A failed criterion is reported with exit code 2.

For a shorter executable check of the same one-hour pulse and its removal in all three branches:

```bash
python -I -B -X utf8 run_rest.py smoke --smoke-seconds 3600 --output outputs/pulse-smoke
```

It computes the pulse and 120 s after removal. Check the output against the release reference with `python -I -B -X utf8 tests/check_smoke.py outputs/pulse-smoke`. It checks full-state integration, real JIT, balances and checkpoint continuation; it does **not** certify long-term recovery. Optional `--case control`, `--case plus`, or `--case minus` selects a single branch. A full recovery branch can also be calculated separately; each command writes a correspondingly named subfolder. The all-branch command is the simplest reproducible procedure.

## Criteria and interpretation

- Uniform 300 s samples in each daily window and the pooled window; mean-normalized linear trend ≤0.1%/day and span ≤1%, with a 1e-6 floor in native units.
- Original 867 physical rows, 1,842 additional pools, five signaling proxies, 175 organelle/ion readouts, and reconstructed spatial/lumen readouts. These groups overlap and must not be added as independent state counts. Unclassified states are not certified by this selection. Flux counters are integrated and balance-checked but need not remain constant.
- Mitochondrial capacity ≥95% of its model reference, the same trend/span limits, and final relative derivative ≤0.1%/day in all three compartments.
- For recovery, last-hour departure from concurrent control ≤0.1% for the reviewed groups and reconstructed observables. Direct stress/damage readouts and capacities must return within 10% of their largest paired excursion, or a 1e-6 relative control-scale floor. At least one direct response must be resolved during each signed pulse.
- The native balance tolerance is 5e-5 in each check's native units; 577 checks are required per block. Solver settings are explicit in each output protocol: signed full-column sparse Jacobian, BDF, strict physical absolute tolerance 1e-11, relative tolerance 3e-9, maximum step 75 s, and 1e-6 absolute tolerance for ten reviewed cumulative counters only.

The thresholds are **project criteria**, not measured healthy-human curves. Passing them establishes a finite-window numerical plateau and recovery under this particular small perturbation. It does not establish exact equilibrium, general resistance to load, or human calibration.

## Checkpoints and state schema

| Checkpoint | SHA-256 | Purpose |
| --- | --- | --- |
| [1448 h](checkpoint_1448h.json) | `4ebc1704f1afdca99bd235b6b668e7e9e76792f545b7045f0471cfc338f2899c` | Recalculate the final three daily windows and pooled 72 h |
| [1520 h](checkpoint_1520h.json) | `e08fe6c9fe4f681640bb213cb5df431f6a0bf5afee37f7e306db560ab63bd61a` | Start a matched intervention/control pair |

Both files preserve the original bytes. [State schema](state_schema.json) includes native column order, baseline and configuration; [readout groups](readout_groups.json) records the public trace labels and indices. Three trace labels are facade aliases of native schema labels; several biological names are repeated, so always address states by **index and name**, not name alone. Units are recorded in the native schema and names; not every state is a concentration.

[Checkpoint provenance](checkpoint_sources.json) identifies the original files. [Portability metadata](portability.json) lists the exact permitted configuration changes caused by public filenames and source hashes. The runner verifies this list and the baseline/schema before converting metadata in memory; no state or biological parameter is changed. Unknown configurations are rejected.

## Reproduce the complete preparation history

```bash
python -I -B -X utf8 run_rest.py prepare --output outputs/preparation-0-1520
```

This command constructs the original fresh state at hour 0 and follows [all 37 ordered stages](preparation.json). The accompanying [ancestry verification](preparation_ancestry.json) records the original checkpoint chain. [Original initial state and RHS](initial_rhs.npz) is included for comparison.

| Model interval | Exchange setting | Continuation/numerics |
| --- | --- | --- |
| 0–24 h | 3600 s | Fresh REST-FIX-005 preparation, 1 h blocks |
| 24–96 h | 3600 s | Normal-profile holding, 1 h blocks |
| 96–240 h | 3600 s | Normal-profile continuation, 1 h blocks |
| 240–728 h | 3600 s | Normal-profile continuation, 1 h blocks |
| 728–1352 h | **600 s** | Runtime exchange override; 24 h blocks, normal profile |
| 1352–1520 h | **600 s** | Strict profile; Jacobian reuse for at most one model hour; 24 h blocks |

The normal profile uses relative tolerance 1e-8, physical absolute tolerance 1e-10 and maximum step 150 s; counter tolerances are recorded in every stage. Amino-acid recovery yield remains **0.900**. Biological parameter records otherwise match throughout the selected chain. Separate diagnostic branches (including the 0.909 yield experiment) are not part of this ancestry.

This is a substantial computation: allow several hours to more than a day, depending on hardware and startup cost per continuation. Only a completed run of this command checks the full preparation dynamically. Restarting at 1448 h checks the final segment; restarting at 1520 h checks a subsequent experiment. The release does not claim that the entire 1520 h preparation was newly recalculated during packaging.

## Source and version boundaries

The frozen engine is under `engine/` (the `rest_runtime/` of 0.9.0; paths `rest_runtime/…` in [source provenance](source_provenance.json) refer to `engine/…`). Its provenance maps original source hashes to publication copies; filename/import adaptation and lazy optional NEURON imports are documented. Since 0.10.0 the host file has five explicit edits that add four keyword arguments, recorded in [host_extension.json](host_extension.json) and [engine_changes.json](engine_changes.json). The 0.11.0 extension adds [optional seeded capture](../docs/RELEASE_0.11.0.md). These resting-state commands keep it off. The configuration changes apply in order, with no edits to the supplied checkpoints. The 0.8.0 R3.2 + S1 engine is not part of this release; it remains at the [v0.9.0 tag](https://github.com/osmirnoff02-cloud/motoneuron/tree/v0.9.0).

**Other computers (since 0.10.1).** The build solves some reference values numerically (mitochondrial renewal reference, RNA initialization, baseline state). Their last digits depend on the processor and the BLAS/numpy kernels, so on another computer the build differs from the release configuration at the level of rounding. `rest_model.port_checkpoint` accepts numbers within 1e-9 relative and solver residuals below 1e-9, uses the baseline of the build, and records what it found in `port_record.json` of each run. Bit-for-bit reproduction of the saved references is therefore specific to the reference machine; elsewhere `tests/check_smoke.py` and the reproduction checks of the experiments apply their tolerances.

The Yellen energy scenario uses explicitly stated expert estimates, not raw human motor-neuron measurements. The underlying private correspondence is not distributed or required at runtime. [Evidence identities and access status](energy_evidence.json) distinguish the original record from its publication-normalized provenance identity; neither hash represents an independently available experimental dataset.

Licensing and authorship are unchanged; see [license](../LICENSE.txt) and [third-party notices](../THIRD_PARTY_NOTICES.md).
