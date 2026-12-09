# Experiment 02: Reduced TDP-43 production, KCNQ2 mis-splicing and the firing threshold

**Halving TDP-43 production for four weeks lowered the firing threshold of the model motor neuron by only 1–2%.** Nuclear TDP-43 settled 17% below the control within about one week, the share of KCNQ2 RNA without exon 5 rose from 1.0% to 6.9%, and normal Kv7.2 channels at the membrane fell by 5.4%. The whole threshold shift passed through the Kv7 current: with that current switched off, the two branches had the same threshold.

This computational experiment runs on the **Motoneuron 0.10.0 engine** (the REST-FIX-005 runtime of release 0.9.0 with explicit extension points, 4,727 states), started from the rest point of the release build. The reference runs were computed on release 0.9.0 with an earlier driver; the driver of this package reproduces them (see [Numerical checks](#numerical-checks)). Each result is one model time series for one parameter set. It is a scenario calculation, not a measurement and not a calibration against human motor neurons.

[Question and protocol](#question-and-protocol) · [Results](#results) · [Comparison with experiments](#comparison-with-experiments) · [Open question](#open-question-kv7-gating-in-human-motor-neurons) · [Checks](#numerical-checks) · [Limits](#limits) · [Reproduce](#reproduce) · [Source and checksums](provenance.json) · [Manifest](manifest.json)

## Question and protocol

If TDP-43 production is halved and held there for four weeks, how far do TDP-43, KCNQ2 channels and the firing threshold of the model motor neuron move, and how much of the threshold change passes through KCNQ2?

| Step | What is done |
| --- | --- |
| Start state | The rest point of the release build (`start/`), computed from the 2528 h rest of the REST-FIX-005 control, which itself continues the published 1520 h state. The time label 2528 h is kept, so time below is counted in hours after 2528 h. At this state the right-hand side of the release build is at rest to within the tolerance of the fixed point, so the control branch of each variant starts from rest rather than from a drifting trajectory. |
| Kv7 conductance | The release value 0.05 nS is replaced by a scenario value of **2 nS** or **5 nS**; the steady-state gate of the release is kept (half-activation −27.3966 mV, slope 11.7788 mV). At these two conductances the largest Kv7 current of the model in a voltage-clamp protocol is 0.75 and 1.9 pA/pF, against about 1–2 pA/pF measured in mouse lumbar motor neurons ([Sharples et al. 2023, doi:10.1113/JP285348](https://doi.org/10.1113/JP285348); the model figure is our arithmetic on the model equation). |
| Control | Rest of the new build, 0–672 h, at each conductance. |
| Reduced TDP-43 production | A branch that leaves the control at 24 h. The gross regulated transcription of the TARDBP precursor RNA is halved; processing, protein clearance, nuclear transport and autoregulation are untouched. Followed to 672 h. |
| Threshold | From the state of both branches at 24, 72, 168, 336 and 672 h: 300 s at rest, then a bisection of the lowest 0.5 s soma current step that gives a spike, to a bracket of 0.02 pA. Done twice: channel working, and Kv7 current off. Each threshold is confirmed by one complete 0.5 s run. |

The amount of intact TDP-43 is the sum of its two intact pools; nuclear TDP-43 is that amount multiplied by the nuclear share. The reduction is applied through the engine keyword `derivative_adjustment` and the switched-off Kv7 current through `kcnq_current_off`; the exact rules are described at the top of [run_experiment.py](run_experiment.py). No file of the package is changed at run time.

## Results

### New level after about one week

The same molecular course was obtained at 2 and 5 nS to the fourth digit: the channel conductance does not act on this chain. Values are the reduced-production branch divided by the control, except where marked.

| Hour | Nuclear TDP-43 | Intact TDP-43 | KCNQ2 RNA without exon 5, control / reduced | Normal Kv7.2 channels, soma | STMN2 mRNA |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 24 (branch starts) | 1.0000 | 1.0000 | 1.00% / 1.00% | 1.0000 | 1.0000 |
| 48 | 0.8964 | 0.8995 | 1.00% / 2.82% | 1.0020 | 0.9873 |
| 72 | 0.8395 | 0.8454 | 1.00% / 5.91% | 0.9859 | 0.9578 |
| 168 | 0.8270 | 0.8336 | 1.00% / 6.86% | 0.9490 | 0.9290 |
| 336 | 0.8269 | 0.8335 | 1.00% / 6.87% | 0.9460 | 0.9286 |
| 504 | 0.8269 | 0.8335 | 1.00% / 6.87% | 0.9459 | 0.9286 |
| 672 | 0.8269 | 0.8335 | 1.00% / 6.87% | 0.9459 | 0.9286 |

Production is halved, but nuclear TDP-43 falls by 17%, because the autoregulation of the model compensates part of the loss. The nuclear share of TDP-43 hardly changes (0.7386 in the control, 0.7327 in the branch): the amount of protein falls, not its distribution. During the first day the number of normal channels is slightly above the control (+0.2% at 48 h) before it falls.

![Course at 2 nS](results/course_g2_release.png)

![Course at 5 nS](results/course_g5_release.png)

Blue: control. Orange: reduced TDP-43 production. Full tables: [results/tables.md](results/tables.md); all numbers: [results/summary.json](results/summary.json).

### Threshold

Lowest 0.5 s soma current step that gives a spike, pA. "Kv7 part" is the threshold with the channel working minus the threshold with the Kv7 current off.

| Kv7 conductance | Hour | Control: channel working / Kv7 off | Reduced: channel working / Kv7 off | Reduced − control, channel working | Kv7 part, control / reduced |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2 nS | 24 | 11.794 / 9.317 | — | — | 2.477 / — |
| 2 nS | 72 | 11.794 / 9.317 | 11.765 / 9.328 | −0.029 (−0.25%) | 2.477 / 2.437 |
| 2 nS | 168 | 11.794 / 9.317 | 11.677 / 9.320 | −0.117 (−0.99%) | 2.477 / 2.357 |
| 2 nS | 336 | 11.794 / 9.317 | 11.677 / 9.320 | −0.117 (−0.99%) | 2.477 / 2.357 |
| 2 nS | 672 | 11.794 / 9.317 | 11.677 / 9.320 | −0.117 (−0.99%) | 2.477 / 2.357 |
| 5 nS | 24 | 12.981 / 7.364 | — | — | 5.617 / — |
| 5 nS | 72 | 12.981 / 7.364 | 12.922 / 7.360 | −0.059 (−0.45%) | 5.617 / 5.562 |
| 5 nS | 168 | 12.981 / 7.364 | 12.732 / 7.355 | −0.249 (−1.92%) | 5.617 / 5.377 |
| 5 nS | 336 | 12.981 / 7.364 | 12.717 / 7.360 | −0.264 (−2.03%) | 5.617 / 5.357 |
| 5 nS | 672 | 12.981 / 7.364 | 12.703 / 7.360 | −0.278 (−2.14%) | 5.617 / 5.342 |

- **The threshold falls by 1% at 2 nS and by about 2% at 5 nS.** The cell becomes slightly easier to excite. The rest voltage of the branch is 0.062 mV (2 nS) and 0.129 mV (5 nS) above the control.
- **The whole shift passes through the Kv7 current.** With the current off, the thresholds of the two branches agree within the search bracket. The Kv7 part of the threshold fell by 4.8% at both conductances, close to the loss of normal channels (5.4%).
- **The shift scales with the conductance.** The Kv7 part of the threshold is 2.3 times larger at 5 nS than at 2 nS, and the shift is 2.4 times larger; in both cases it is about 5% of the Kv7 part.
- **The control did not drift.** Its threshold is identical at 24, 72, 168, 336 and 672 h at both conductances. Over the same 648 h the number of normal Kv7.2 channels in the control fell by 0.005% (2 nS) and 0.015% (5 nS), because the rest point belongs to the release build at 0.05 nS and not to the 2 or 5 nS build used here. Those residuals are far below the differences reported above, and every comparison in this record is between a branch and its own control at the same hour.

### This is an upper bound within the model

How much the Kv7 current contributes to the threshold depends on the shape of its steady-state gate, and that shape is not known for human motor neurons. With the gate of the release, 2.6% of the channels are open at rest, and switching the Kv7 current off lowers the threshold by 21% (2 nS) or 43% (5 nS). In a separate probe of the same build with a steeper gate fitted to the recordings from mouse motor neurons cited above (half-activation about −30.5 mV after an assumed 14 mV junction-potential correction, slope 4.5 mV), almost no channels are open at rest, and switching the current off changes the threshold by only 0.022 pA (2 nS) or 0.057 pA (5 nS). By proportion, the same 5% loss of channels would then move the threshold by about 0.001–0.003 pA. This last figure is an estimate; it was not computed as a separate long run, and the probe is not part of this bundle.

### The result does not depend on the starting state

The same experiment was first run from the working state of the research project at 2528 h, before its rest point was computed, and then repeated from the rest point released here. The molecular course agreed to the fourth digit, and the largest difference in any reported state was about 1e-4. The 2 nS thresholds were identical. At 5 nS the control threshold of the earlier run was one search step lower (12.966 pA against 12.981 pA, the bracket being 0.02 pA) at four of the five hours, so the reported fall of the branch changed from 2.03% to 2.14%. Only the run from the rest point is published, because its control is a genuine rest state; the earlier run is retained in the research archive.

## Comparison with experiments

The pathway itself is a published observation. Joseph et al. 2025 ([Nat Neurosci, doi:10.1038/s41593-025-02096-w](https://doi.org/10.1038/s41593-025-02096-w)) reported that loss of TDP-43 causes skipping of KCNQ2 exon 5 and intrinsic hyperexcitability in human iPSC-derived neurons, and that a splice-correcting antisense oligonucleotide restores excitability. Guo et al. ([bioRxiv, doi:10.1101/2025.08.28.672801](https://doi.org/10.1101/2025.08.28.672801)) independently list KCNQ2 exon skipping among TDP-43-dependent splicing changes; in their cortical-like neurons, KCNQ2 knockdown reduced network activity on multielectrode arrays.

The model result is much smaller than the reported depolarisation and increase of spontaneous firing after TDP-43 knockdown. The comparison is not like for like, and we list the differences instead of claiming agreement or disagreement:

| | This calculation | Knockdown experiments |
| --- | --- | --- |
| Depth of TDP-43 loss | Production halved; nuclear protein −17% | Knockdown to a small fraction of the control level |
| Mis-spliced KCNQ2 | 6.9% of KCNQ2 RNA | Much larger increase of the exon-5-skipped isoform |
| Effect of the skipped isoform | Loss of normal channels only; no dominant suppression of the remaining channels | Reported to carry no normal current, to reach the surface poorly and to reduce the surface level of co-expressed normal subunits |
| Kv7 gate | Assumed (release gate; a mouse-like gate gives almost no effect) | Not reported for human motor neurons |
| Readout | Lowest 0.5 s current step that gives one spike; one start state; 23 °C | Rest voltage and spontaneous firing in patch clamp at 32–35 °C; network activity on multielectrode arrays |
| Other TDP-43 targets | Only the represented chain acts on the membrane | All targets of TDP-43 change together |

A deeper loss of TDP-43 and a dominant-negative action of the skipped isoform were not tested here for the threshold. [Experiment 03](../tdp43-stmn2-recovery/README.md) and [Experiment 04](../tdp43-nuclear-leak/README.md) follow the molecular chain, including normal KCNQ2 channels, under a quarter of the production and under a leak of TDP-43 from the nucleus.

## Open question: Kv7 gating in human motor neurons

Whether the pathway TDP-43 → KCNQ2 has a noticeable effect on the threshold in this model is decided by measurements that we could not find for human motor neurons:

1. the voltage dependence of the Kv7 (XE991- or linopirdine-sensitive) current: half-activation voltage, slope, and the share of channels open near the rest voltage;
2. the size of that current per cell or per unit of capacitance;
3. the change of rheobase and rest voltage after a Kv7 blocker in the same cells;
4. the share of exon-5-skipped KCNQ2 RNA as a function of the remaining nuclear TDP-43, and whether the skipped isoform suppresses normal channels.

Data of this kind, including negative results, would replace the assumed gate and the scenario conductance. See also the [data requests](../../DATA_REQUESTS.md).

## Numerical checks

- All accepted history blocks passed the native end-of-block checks of the model: 29 control and 27 branch blocks at each conductance, 112 in all. The largest deviation is 1.9e-5 against the limit 5e-5; the branched-transport balance passed in every block. No block was discarded and none is unused.
- Before the runs, the right-hand side with the reduction rule differed from the one without it in the TARDBP precursor component only, by exactly half of its gross production. The rule was called in every branch block and never in the control.
- The first state of each branch is bitwise equal to the control state at 24 h from which it was continued.
- Each threshold was confirmed by a complete 0.5 s run at the firing bound of each arm: exactly one spike in every arm, native checks passed (largest 1.7e-5). Probes that stop at the first spike have no end-of-block checks.
- The reference runs were computed on release 0.9.0 with an earlier driver that applied the scenario settings by replacing functions of the frozen runtime at run time. A partial fresh run with the driver of this package (build check, control 0–48 h, branch 24–48 h, threshold search at 24 h with the channel working and with the Kv7 current off) reproduced the reference: the history samples and both thresholds (11.794 and 9.317 pA) are identical, with one spike in each confirmation run, and all 36 stages are identical bit for bit to the stages of the reference run (right-hand sides, trajectories, accepted steps, checkpoints, native checks). That run used an earlier draft engine with four host edits; with the five-edit engine of this package the build check, the control to 24 h and the threshold search were repeated (34 stages, again identical bit for bit), and the branch blocks from 24 to 192 h are reproduced bit for bit in the check of [Experiment 03](../tdp43-stmn2-recovery/README.md). Record: [reproduction.json](reproduction.json).

## Limits

- **Scenario numbers:** Kv7 conductance 2 and 5 nS, the gate of the release, production factor 0.5. None of them is measured in human motor neurons.
- **Time constants of the KCNQ2 chain** (RNA 4 h, channel 24 h, membrane turnover 12 h, delivery 4 h) are module assumptions. They set how fast the new level is reached, not its height.
- **Energy references** of the carbon metabolism are those of the release build (0.05 nS) and were not recomputed, so conclusions use the paired difference between the branch and its control.
- **One start state, 23 °C, one readout.** Firing frequency during long steps, adaptation and other measures of excitability were not computed.
- **STMN2** falls by 7% in this run but does not act on the electrical part of this build; its course, dose dependence and return are computed in [Experiment 03](../tdp43-stmn2-recovery/README.md).
- The corresponding development-plan items remain open; this experiment does not close them.

## Reproduce

Install the [pinned Python 3.12 environment](../../README.md#quick-start) and run from the repository root. `WORK` is a new folder outside the repository; nothing is replaced, every stage writes into its own new folder.

Short check, about one hour on one core of a desktop computer (build check, control to 48 h, branch 24–48 h, one threshold search):

```bash
python -I -B -X utf8 experiments/tdp43-kcnq2-threshold/run_experiment.py . experiments/tdp43-kcnq2-threshold/start/checkpoint_rest_2528h.json experiments/tdp43-kcnq2-threshold/start/final_rhs_rest_2528h.npz WORK g2_release 2 -27.3966 11.7788 1 check control:48 loss:24:48 probe:ctl:24
python -I -B -X utf8 experiments/tdp43-kcnq2-threshold/extract_reference.py WORK NEW_REFERENCE
python -I -B -X utf8 experiments/tdp43-kcnq2-threshold/check_reproduction.py experiments/tdp43-kcnq2-threshold/reference NEW_REFERENCE reproduction_new.json
```

The `check` stage first compares the right-hand side at the start state with the one saved for the release build, where the Kv7 conductance is 0.05 nS. At 2 and 5 nS the larger Kv7 current changes the voltage rates and the ion, ATP and proton fluxes that follow from them, so the driver prints `CHECK rhs bitwise equal False changed 78` and writes the largest differences to `check/rhs_comparison.json` in the work folder. This is expected and the reference run printed the same line; with the release conductance (`WORK g0p05_release 0.05 -27.3966 11.7788 1 check`) the two right-hand sides are bitwise equal. The lines after it check the TDP-43 rule (only `TARDBP_precursor_RNA` changes, by the expected amount) and a 60 s block with the rule (accepted, native checks below 5e-5).

`check_reproduction.py` compares what the new run contains with the reference: history samples by `abs(new − ref) / (1 + abs(ref)) ≤ 3e-5`, thresholds within 0.02 pA with the same spike count in the confirmation run, and the native checks of every new block. It exits with code 0 when all comparisons pass.

Full run of one variant (replace the last arguments; about 7 hours of history and 20–60 minutes per threshold search on the same computer):

```bash
... WORK g2_release 2 -27.3966 11.7788 1 check control:672 loss:24:672 probe:ctl:24 probe:ctl:72 probe:loss:24:72 probe:ctl:168 probe:loss:24:168 probe:ctl:336 probe:loss:24:336 probe:ctl:672 probe:loss:24:672
... WORK g5_release 5 -27.3966 11.7788 1 (the same commands)
```

Tables and figures from a reference folder:

```bash
python -I -B -X utf8 experiments/tdp43-kcnq2-threshold/analyze.py experiments/tdp43-kcnq2-threshold/reference NEW_RESULTS
```

## Files

| Path | Content |
| --- | --- |
| [run_experiment.py](run_experiment.py) | Build, rest histories, reduction branch and threshold searches |
| [extract_reference.py](extract_reference.py) | Compact records from a work folder |
| [analyze.py](analyze.py) | Tables, summary and figures from compact records |
| [check_reproduction.py](check_reproduction.py) | Comparison of a new run with the reference |
| `start/` | Rest point of the release build and its right-hand side |
| `reference/` | Hourly samples of 22 named states for both branches, block records and threshold searches at 2 and 5 nS |
| `results/` | [Tables](results/tables.md), [summary](results/summary.json) and two figures |
| [reproduction.json](reproduction.json) | Result of the partial fresh run |
| [provenance.json](provenance.json), [manifest.json](manifest.json) | Sources, checksums and the list of files |

The reference contains hourly samples of selected states, not complete trajectories; the complete block records (about 6 GB) stay in the research archive.
