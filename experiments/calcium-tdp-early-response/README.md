# Experiment 01: Early calcium, calpain and TDP-43 response

**A brief AMPA load increased TDP-43 cleavage in this model, but did not produce substantial aggregate accumulation over two minutes.** Blocking calpain during exposure reduced the extra cumulative primary cleavage by **67.5%** at 120 s. The effect of the block on net pore export was numerically unresolved.

This is a computational experiment using **Motoneuron 0.8.0, R3.2 + S1**, case `legacy-C1-G1`, with 4,727 states including bookkeeping counters. All four arms reached 120 s at both ordinary and tighter tolerances. These are model time series for one parameter set, not biological replicates or measurements in human motor neurons.

[Question and protocol](#question-and-protocol) · [Results](#results) · [Reproduce](#reproduce) · [Source and checksums](provenance.json) · [Public-bundle manifest](manifest.json)

## Question and protocol

Does suppressing calpain change the early response of intact nuclear TDP-43 and aggregated material to an AMPA load that raises calcium?

Each arm starts from the same untreated release initialization. Exposure lasts 60 s, followed by 60 s after both inputs are removed. The resting arm measures drift of that shared initial state; it is not an experimentally established healthy steady state.

| Arm | Mean AMPA opening, 0–60 s | Calpain catalytic block, 0–60 s | 60–120 s |
| --- | ---: | ---: | --- |
| `rest` | 0 | 0 | Both inputs remain zero |
| `load` | 0.001 | 0 | Both inputs zero |
| `block` | 0 | 1 | Both inputs zero |
| `load_block` | 0.001 | 1 | Both inputs zero |

ADAR2 activity is 1 throughout. Calcium is calculated from the model's currents, buffering and clearance; it is not imposed as a concentration clamp. The complete, instantaneous calpain block is a mechanistic control. Neither the block nor AMPA opening represents a drug concentration. No additional mechanism for calpain-driven nucleoporin destruction or dynamic retention of TDP-43 by nuclear RNA was introduced for this experiment.

We compare **load − rest** and **load + block − block alone** at 60 and 120 s. Their difference is the interaction: how blocking calpain changes the load response. This separates an effect of loading from an effect of the block on that loading response.

## Results

At 60 s, the load increased somatic free calcium by **0.617 nM** relative to rest. During complete blockade, cumulative primary cleavage stayed at zero; cleavage resumed after blockade ended. At 120 s, the excess cleavage was 5.7250e-7 normalized TDP units without blockade and 1.8587e-7 with blockade during exposure: a 67.5% reduction in the **load-induced increment**, not a 67.5% reduction in all TDP-43 or total cleavage.

The following values and all three figures use the tighter runs. Full-precision endpoint contrasts and all numerical resolution flags are in [contrasts.csv](results/contrasts.csv); headline calculations are also available in [summary.json](summary.json).

| Observable at 120 s | Load − rest | Load + block − block alone |
| --- | ---: | ---: |
| Cumulative primary cleavage, normalized TDP units | +5.7250e-7 | +1.8587e-7 |
| Intact nuclear TDP-43, µM cytoplasmic-volume equivalent | −3.4596e-6 | −3.1998e-6 |
| Intact cytoplasmic TDP-43, same units | +2.8398e-6 | +2.9665e-6 |
| Cumulative net export, same units | +3.0851e-6 | +3.0846e-6 |
| Aggregated fragments, normalized N-lineage equivalents | +5.1060e-11 | +2.2371e-11 |
| Total aggregated material, same units | +4.3041e-10 | +4.0492e-10 |

Even at rest, intact nuclear TDP-43 fell from approximately **0.67338 to 0.66301 µM equivalent**. This drift was about **3,000 times larger** than the additional nuclear decrease associated with loading. Loading increased cumulative net export, but the difference in this load effect between blocked and untreated arms did not meet the numerical resolution criterion at either endpoint. The interaction for calcium was also unresolved.

The initial aggregate pool was **0.029385** normalized units. The extra total aggregation under load without blockade was about **0.0000015%** of that initial pool. This does not establish formation of a visible inclusion, its cellular location, or a transition from nuclear loss to cytoplasmic inclusions. Longer-term behavior remains open.

### Early response

![Calcium, calpain, primary cleavage, intact TDP-43 and net export contrasts](results/early_response.png)

**Blue solid:** load − rest. **Orange dashed:** load + block − block alone. Shading marks the 0–60 s exposure; inputs return to zero at 60 s. At the switching time, the instantaneous activity readout uses the new block setting, whereas cumulative cleavage includes the preceding exposure. The panels show different quantities and axis scales.

### Intact and aggregated pools in all four arms

![Intact nuclear and cytoplasmic TDP-43 and aggregate pools in all four arms](results/tdp_pools.png)

Gray solid: rest; blue dashed: load; ochre dash-dot: block alone; purple dotted: load plus block. Similar trajectories overlap. Nuclear and cytoplasmic intact pools include free TDP-43 and its transport-carrier complex and are amounts divided by the **cytoplasmic reference volume**. The nuclear value is not the concentration per nuclear volume. Aggregate pools are whole-cell quantities, with intact protein and fragments counted separately.

### Aggregation and pore traffic

![Aggregate and bidirectional pore-transport contrasts](results/aggregation_transport.png)

The same blue/orange pairwise contrasts are used. Import and export are **opposing cumulative flows**; net export is export minus import. A change in nuclear amount also includes loss of intact protein and therefore is not identical to net pore export. The model does not label each molecule's origin or the location where it aggregates.

## Numerical checks and limits

- All eight arms reached 120 s with finite trajectories and the same SHA-256 of the complete initial state: `682c3226cf3f788d63a44f18d8a0bac1a35883a97bb2371d2c0eb0970b9fc8ac`.
- Ordinary BDF settings: `rtol=1e-8`, `atol=1e-10`, `max_step_s=0.5`. Tighter settings: `rtol=3e-9`, `atol=1e-11`, `max_step_s=0.25`. Both use a sparse Jacobian, centered solver coordinates and nominal 1 s output spacing. Additional initialization samples may be saved. Analysis compares the common integer-second grid.
- Each specified TDP, aggregate and nuclear-transport accounting residual must be below `1e-7` in its own units. Observed maxima include 6.15e-15 for the TDP family, 5.26e-17 for aggregates, and 9.22e-15 µM equivalent for nuclear projection. See [validation.json](results/validation.json).
- An endpoint contrast is marked **resolved** only when its magnitude exceeds `max(10 × ordinary/tight difference, 1e-12)` in that observable's native units. Of 66 comparisons, 60 passed this numerical rule; all six unresolved entries, including exact-zero blocked cleavage at 60 s, remain in the table. These flags are not p-values or estimates of biological variability.
- Source hash checks, settings and environment versions accompany every historical arm. Renamed public scripts have new hashes and generate their own execution records. The original runner hash remains in [provenance.json](provenance.json); historical records are not relabeled as executions of the edited script.

This is a short conditional experiment in one initialization and parameter set. Numerical reproducibility does not establish human physiological validity, a causal mechanism of ALS, or an effective treatment.

## Reproduce

Use Python **3.12** and the repository's pinned `requirements-lock.txt`. Historical calculations used Python 3.12.10, NumPy 2.5.4, SciPy 1.18.1 and Numba 0.68.0 on Windows. Run the following commands from the repository root. Every output directory must be new.

First, reproduce the analysis and figures from the eight bundled model time series:

```bash
python -I -B -X utf8 experiments/calcium-tdp-early-response/analyze.py experiments/calcium-tdp-early-response/reference outputs/calcium-tdp-analysis
python -I -B -X utf8 experiments/calcium-tdp-early-response/check_reproduction.py analysis outputs/calcium-tdp-analysis
```

To rerun all four arms and their tighter counterparts using the pinned 0.8.0 runtime:

```bash
python -I -B -X utf8 experiments/calcium-tdp-early-response/run_experiment.py . outputs/calcium-tdp-runs rest load block load_block
python -I -B -X utf8 experiments/calcium-tdp-early-response/run_experiment.py . outputs/calcium-tdp-runs rest load block load_block --tight
python -I -B -X utf8 experiments/calcium-tdp-early-response/analyze.py outputs/calcium-tdp-runs outputs/calcium-tdp-new-analysis
```

For the single complete arm used by the publication reproduction check:

```bash
python -I -B -X utf8 experiments/calcium-tdp-early-response/run_experiment.py . outputs/calcium-tdp-replay load
python -I -B -X utf8 experiments/calcium-tdp-early-response/check_reproduction.py arm outputs/calcium-tdp-replay/load --arm load
```

Compilation takes several minutes; a full 120 s arm can take roughly 20–35 minutes or more depending on the machine. Real Numba JIT must be enabled. The runner verifies the signed runtime manifest before model import, saves the protocol before integration, refuses to reuse arm folders, and writes full states, a checkpoint, observations, numerical checks and a completion record. Progress messages report model time without changing the solver settings.

The independent-arm checker compares 11 observables at every integer second from 0 through 120. Each replay/reference difference must be at most `max(10 × ordinary/tight reference difference, 1e-12)` in that observable's native units. This is a reproduction envelope, not biological uncertainty. It also checks initialization, protocol, accounting residuals and actual compiled Numba signatures. The analysis checker requires exact numerical tables and resolution flags; image byte equality additionally depends on the plotting environment.

The `RELEASE` argument (`.` above) can instead point to an extracted **v0.8.0** repository. Keep the experiment scripts outside that immutable extraction or copy only this experiment folder into it. This permits reproduction against the original model tag even if `main` later develops further. The runtime manifest must match SHA-256 `f8673d99f688277d6e48cf33fcfb468214d85bcb1e4d0d6fd9ac06e6d5aec4ad`.

## Files and provenance

| Path | Contents |
| --- | --- |
| [run_experiment.py](run_experiment.py) | Four-arm protocol and public execution receipts |
| [analyze.py](analyze.py) | Matched contrasts, numerical flags and three figures |
| [check_reproduction.py](check_reproduction.py) | Analysis and independent-arm comparison with the published reference |
| [reference](reference) | Eight model-observation CSVs, original protocols, completion records and numerical checks |
| [results](results) | Three PNGs, absolute values, endpoint contrasts and accounting checks |
| [provenance.json](provenance.json) | Original/public paths and hashes, original model commit and runner identity |
| [reproduction.json](reproduction.json) | Actual independent publication checks and their scope |
| [manifest.json](manifest.json) | SHA-256 of every file in this experiment except the manifest itself |

The full original state trajectories and checkpoints remain in the research archive and are regenerated by the runner; they are not included in this compact public bundle. No laboratory correspondence or personal contact details are included.

[All experiments](../README.md) · [Project README](../../README.md) · [Model 0.8.0](https://github.com/osmirnoff02-cloud/motoneuron/releases/tag/v0.8.0)
