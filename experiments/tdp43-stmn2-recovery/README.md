# Experiment 03: STMN2 under reduced TDP-43 production, and its return

**In the model, STMN2 fell about half as far as nuclear TDP-43 and reached its new level within about one week.** The regrowth support index fell even less and more slowly. The loss was fully reversible: after TDP-43 production returned to normal, every reported quantity came back to the control within one to two weeks.

This computational experiment runs on the **Motoneuron 0.10.0 engine** (the REST-FIX-005 runtime of release 0.9.0 with explicit extension points, 4,727 states). It starts from the rest point of the release build, the same start state as [Experiment 02](../tdp43-kcnq2-threshold/README.md). Each result is one model time series for one parameter set. It is a scenario calculation, not a measurement and not a calibration against human motor neurons.

[Question and protocol](#question-and-protocol) · [Results](#results) · [Comparison with experiments](#comparison-with-experiments) · [Checks](#numerical-checks) · [Limits](#limits) · [Reproduce](#reproduce) · [Source and checksums](provenance.json) · [Manifest](manifest.json)

## Question and protocol

If TDP-43 production is lowered for weeks, how far and how fast do STMN2 RNA, STMN2 protein in the cell body and in the axon, and the regrowth support index of the model follow? How does the dose matter, and does the loss reverse when production returns?

| Branch | What is set | Hours after the time label 2528 h |
| --- | --- | --- |
| Control | Rest of the scenario build | 0–672 (the control of Experiment 02) |
| ×0.5 | Gross transcription of the TARDBP precursor RNA halved from 24 h | 24–672 (the reduced-production branch of Experiment 02) |
| ×0.25 | Gross transcription quartered from 24 h | 24–672 |
| Return | ×0.5 from 24 h to 192 h (168 h of reduction), then full production | 192–528 |

The build is the 2 nS variant of Experiment 02 (Kv7 conductance 2 nS, steady-state gate of the release). The rule changes only the gross formation of the TARDBP precursor (state `TARDBP_precursor_RNA`). RNA processing, protein clearance, nuclear transport and the autoregulation of the model are not changed. It is applied through the engine keyword `derivative_adjustment`; the exact rule is described at the top of [run_experiment.py](run_experiment.py). No file of the package is changed at run time.

Nuclear TDP-43 is the amount of intact TDP-43 (`TDP_U + TDP_P`) multiplied by its nuclear share (`nuclear_intact_TDP_fraction`). STMN2 mRNA, STMN2 protein in the cell body, the model axon readout and the regrowth support index are states `STMN2_mRNA`, `STMN2_body_proxy`, `STMN2_axon_proxy` and `regrowth_support_index`.

## Results

Every number is the branch divided by the control at the same hour, unless marked otherwise.

### New level at 672 h

| Quantity | ×0.5 | ×0.25 | Loss at ×0.25 / loss at ×0.5 |
| --- | ---: | ---: | ---: |
| Formation of the TARDBP precursor | 0.500 | 0.250 | 1.5 |
| Nuclear TDP-43 | 0.827 | 0.655 | 2.0 |
| Productive nuclear STMN2 RNA | 0.929 | 0.840 | 2.2 |
| STMN2 mRNA | 0.929 | 0.841 | 2.2 |
| STMN2 protein in the cell body | 0.937 | 0.848 | 2.4 |
| STMN2 in the axon, model readout | 0.929 | 0.841 | 2.2 |
| STMN2 in the axon with the delivery link (any path 0.3–96 h) | 0.937 | 0.848 | 2.4 |
| Regrowth support index | 0.978 | 0.938 | 2.8 |
| Normal KCNQ2 channels on the soma | 0.946 | 0.867 | 2.5 |
| KCNQ2 RNA without exon 5 (value; control 1.00%) | 6.87% | 14.30% | — |

- **Autoregulation absorbs part of the loss.** Production is lowered by 50% and 75%, nuclear TDP-43 by 17% and 35%.
- **The chain widens the dose difference.** The deficit of production differs 1.5-fold between the two doses, that of nuclear TDP-43 2.0-fold, of STMN2 2.2-fold and of the regrowth support index 2.8-fold.
- **Mis-splicing of STMN2.** The control has no cryptic STMN2 RNA (its pool is about 10⁻³²⁰). Under reduced production it appears, and productive STMN2 RNA falls by 7.1% and 16.0% while the STMN2 precursor does not change, so about 7% and 16% of STMN2 is mis-spliced. The ratio of the cryptic and productive pools is not the share of mis-splicing, because the two RNAs have different lifetimes.
- **The module formula describes the assembled model.** The STMN2 mRNA formula of the module, as a function of nuclear TDP-43 with one constant fitted on ×0.5 (control input 1.039), predicts 0.84051 for ×0.25 against 0.84051 computed (difference 4·10⁻⁷). The control sits at the upper limit of the formula (1/0.99), so the first 1.4% of a nuclear TDP-43 loss does not change STMN2.
- **Delivery link.** A separate link "cell body → in transit → axon" ([axon_delivery.py](axon_delivery.py); not part of the neuron) driven by the saved histories gives the axon the level of the protein in the cell body; the model readout of the axon follows the mRNA instead. The length of the path changes only the timing, not the level. Recomputing the model readout from the same histories gave the saved values (0.9286 and 0.8405).
- **Both branches reached their level.** At 672 h every quantity above changes by less than 10⁻⁴ of its deficit per day.

![Course of the four branches](results/figure.png)

Blue: control. Orange: ×0.5. Green: ×0.25. Yellow: return. Dashed on the axon panel: the delivery link with a 24 h path. Full tables: [results/tables.md](results/tables.md); all numbers: [results/summary.json](results/summary.json); hourly course: [results/courses.csv](results/courses.csv).

### How long it takes

Time to half of the final deficit, hours after the start of the reduction (24 h):

| Quantity | ×0.5 | ×0.25 |
| --- | ---: | ---: |
| Nuclear TDP-43 | 20 | 25 |
| STMN2 mRNA | 42 | 49 |
| STMN2 protein in the cell body | 50 | 54 |
| Axon, model readout | 92 | 100 |
| Axon with the delivery link, path 0.3 / 4 / 24 / 96 h | 52 / 56 / 76 / 128 | 57 / 61 / 80 / 132 |
| Regrowth support index | 125 | 140 |

STMN2 mRNA and the protein in the cell body reach their new level in about one week, the axon and the regrowth support index in two to three weeks. All these times follow from assumed numbers of the model (mRNA 22 h, axon readout 61 h, regrowth support index 26 h, TDP-43 lifetime 143.55 h). We did not find a measured time course of STMN2 loss in human motor neurons.

### Return

Production returned to normal at 192 h, after 168 h at ×0.5. Share of the deficit at 192 h that has been recovered:

| After | Nuclear TDP-43 | STMN2 mRNA | Protein in the cell body | Axon, model readout | Axon with the delivery link, path 4 / 96 h | Regrowth support index |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 h | 72% | 29% | −4% | −2% | −16% / −15% | −11% |
| 72 h | 99.8% | 91% | 89% | 36% | 84% / 4% | 9% |
| 168 h | 100% | 99.9% | 99.7% | 86% | 99.6% / 63% | 76% |
| 336 h | 100% | 100% | 100% | 99% | 100% / 93% | 98% |

A minus sign means that in the first day after the return the protein in the cell body, the axon and the regrowth support index moved further away from the control before they came back.

### The protein in the cell body first rises, and dips after the return

During the first 30 h of reduced production, STMN2 protein in the cell body is 0.9–1.0% above the control (largest at 34–35 h), while STMN2 mRNA has hardly changed. After the return it dips from 0.937 to 0.922 of the control at 206 h and is back at its pre-return level about 26 h after the return. Normal KCNQ2 channels behave in the same way (+0.2–0.3% at 39–42 h). A likely explanation is the shared translation resource of the model: less TDP-43 synthesis leaves more for the other proteins, and the reverse after the return. In the research analysis, at 36 h there were 41% fewer ribosome places on TARDBP RNA and 12% more charged tRNA than in the control (these states are not in the bundled reference). The contributions were not separated; this is a property of the model, not an observation.

### The result does not depend on the start state

The four branches were first computed from the working state of the research project at 2528 h and then again from the rest point released here. The largest differences between the two starts were 1.2·10⁻⁶ in the final levels, 1.1·10⁻⁵ (relative) in the half times and 4·10⁻⁶ in the recovered shares. Only the run from the rest point is published.

## Comparison with experiments

- **Form of the dependence.** In an earlier check of the research project, the variant of this formula with Hill coefficient 0.5 agreed with five neuronal data sets from the open processed tables of the Fratta laboratory ([frattalab/cryptic_biology](https://github.com/frattalab/cryptic_biology); dose curves in the system of [Brown et al. 2022, doi:10.1038/s41586-022-04436-3](https://doi.org/10.1038/s41586-022-04436-3)). There, cryptic STMN2 RNA in neurons was 0.35–0.71 with 0.10–0.40 of TDP-43 RNA remaining. In this experiment nuclear TDP-43 falls only to 0.65 and mis-splicing reaches 7–16%: the branches do not reach the depth of the measured knockdowns.
- **Times.** We found nothing to compare with: no day-by-day course of STMN2 loss and return in human motor neurons.
- **Reversibility** is complete in the model. Antisense oligonucleotides that restore STMN2 splicing while TDP-43 stays low are a different experiment and were not computed here.

## Numerical checks

- Before the runs: with factor 0 the reduction rule gives a bitwise identical right-hand side; with 0.75 only `TARDBP_precursor_RNA` changes, by exactly the expected amount (−3.472222222222222·10⁻⁵).
- All 97 history blocks were accepted (control 29, ×0.5 27, ×0.25 27, return 14). The largest deviation of the native end-of-block checks is 1.86·10⁻⁵ against the limit 5·10⁻⁵; the branched-transport balance passed in every block. The rule was called in all 54 blocks of the two reduction branches and in no block of the control and the return.
- The first state of each branch is bitwise equal to the state of its parent at the hour it leaves it (all 4,727 states): the control at 24 h for ×0.5 and ×0.25, ×0.5 at 192 h for the return.
- Compute time of the reference runs: ×0.25 3.0 h, return 1.0 h (sum over blocks).
- A partial fresh run with this package — the short check below, extended by the ×0.5 branch to 192 h and the return to 216 h — reproduced the reference: the history samples (7,320 values) are identical, the rule checks agree, every branch starts bit for bit from its parent, and all 15 stages are identical bit for bit to the stages of the reference runs (right-hand sides, trajectories, accepted steps, checkpoints, native checks, rule calls). The only recorded difference is a label: in stages with the rule off, the drivers of the reference runs wrote the last scale set by an earlier command into the protocol, while this driver writes none. Record: [reproduction.json](reproduction.json).

## Limits

- **One parameter point:** Kv7 2 nS, the gate of the release, 23 °C. At 5 nS the molecular course of Experiment 02 was the same to the fourth digit.
- **Lower production is only one way to lose TDP-43.** In disease the protein leaves the nucleus and aggregates; [Experiment 04](../tdp43-nuclear-leak/README.md) computes a passive leak from the nucleus.
- **The regrowth support index** is a dimensionless index of one protocol, not axon length or growth. STMN2 does not act on the electrical part of this build.
- **The delivery link** is computed on top of the saved histories and is not part of the neuron.
- **Time constants** of the STMN2 chain are model assumptions.
- No calibration against human motor neurons. The corresponding development-plan items remain open; this experiment does not close them.

## Reproduce

Install the [pinned Python 3.12 environment](../../README.md#quick-start) and run from the repository root. `WORK` is a new folder outside the repository; nothing is replaced, every stage writes into its own new folder. The start files are those of Experiment 02.

Short check, about 10 minutes on one core of a desktop computer (rule checks, control to 24 h, one ×0.25 block 24–48 h):

```bash
python -I -B -X utf8 experiments/tdp43-stmn2-recovery/run_experiment.py . experiments/tdp43-kcnq2-threshold/start/checkpoint_rest_2528h.json experiments/tdp43-kcnq2-threshold/start/final_rhs_rest_2528h.npz WORK g2_release 2 -27.3966 11.7788 1 rule:0 rule:0.75 control:24 loss:24:48:0.75
python -I -B -X utf8 experiments/tdp43-stmn2-recovery/extract_reference.py WORK/g2_release NEW_REFERENCE
python -I -B -X utf8 experiments/tdp43-stmn2-recovery/check_reproduction.py experiments/tdp43-stmn2-recovery/reference NEW_REFERENCE reproduction_new.json
```

`check_reproduction.py` compares what the new run contains with the reference: history samples by `abs(new − ref) / (1 + abs(ref)) ≤ 3e-5`, the native checks of every new block, the start of every branch from its parent, and the rule checks. It exits with code 0 when all comparisons pass.

Full run (about 9 hours of history on the same computer; the control and ×0.5 are the blocks of Experiment 02 and are reused when the same `WORK` is given):

```bash
... WORK g2_release 2 -27.3966 11.7788 1 rule:0 rule:0.75 control:672 loss:24:672 loss:24:672:0.75 return:24:192:528
```

Tables and figure from a reference folder:

```bash
python -I -B -X utf8 experiments/tdp43-stmn2-recovery/analyze.py experiments/tdp43-stmn2-recovery/reference/g2_release NEW_RESULTS
```

## Files

| Path | Content |
| --- | --- |
| [run_experiment.py](run_experiment.py) | Experiment 02 driver with the commands `loss:H0:H:SCALE`, `return:H0:HR:H` and `rule:SCALE` |
| [extract_reference.py](extract_reference.py) | Compact records from a work folder (shared with Experiment 04) |
| [analyze.py](analyze.py) | Tables, summary and figure from compact records |
| [axon_delivery.py](axon_delivery.py) | Separate axonal delivery link and the STMN2 module formula |
| [check_reproduction.py](check_reproduction.py) | Comparison of a new run with the reference (shared with Experiment 04) |
| `reference/` | Hourly samples of 30 named states for the four branches, block records, start checks and rule checks |
| `results/` | [Tables](results/tables.md), [summary](results/summary.json), [hourly course](results/courses.csv) and the figure |
| [reproduction.json](reproduction.json) | Result of the partial fresh run with this package |
| [provenance.json](provenance.json), [manifest.json](manifest.json) | Sources, checksums and the list of files |

The reference contains hourly samples of selected states, not complete trajectories; the complete block records stay in the research archive.
