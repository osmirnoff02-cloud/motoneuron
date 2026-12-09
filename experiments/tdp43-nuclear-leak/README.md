# Experiment 04: TDP-43 leaves the nucleus through the pore

**A faster passive leak of TDP-43 from the nucleus, held for four weeks, left the model nucleus almost full.** After a fall within the first hour, the autoregulation of the model raised TDP-43 synthesis, and nuclear TDP-43 came back to −2% (leak ×3) and −8% (leak ×10) of the control. The extra protein stayed in the cytoplasm (×1.26 and ×2.14), and total TDP-43 rose. STMN2 followed nuclear TDP-43 exactly as it does when production is lowered.

This computational experiment runs on the **Motoneuron 0.10.0 engine** (the REST-FIX-005 runtime of release 0.9.0 with explicit extension points, 4,727 states). It starts from the rest point of the release build, the same start state as [Experiment 02](../tdp43-kcnq2-threshold/README.md). Each result is one model time series for one parameter set. It is a scenario calculation, not a measurement and not a calibration against human motor neurons.

[Question and protocol](#question-and-protocol) · [Results](#results) · [Answer](#answer) · [Checks](#numerical-checks) · [Limits](#limits) · [Reproduce](#reproduce) · [Source and checksums](provenance.json) · [Manifest](manifest.json)

## Question and protocol

If TDP-43 leaves the nucleus through the pore faster while its production does not change, what happens to TDP-43 in the nucleus and in the cytoplasm, to its total amount, and to STMN2 and KCNQ2? How does this differ from a plain reduction of production ([Experiment 03](../tdp43-stmn2-recovery/README.md))?

| Branch | What is set | Hours after the time label 2528 h |
| --- | --- | --- |
| Control | Rest of the scenario build | 0–672 (the control of Experiments 02 and 03) |
| Leak ×3 | Passive pore permeability for TDP-43 alone (1·10⁻⁵ s⁻¹ in the model) ×3 from 24 h | 24–672 |
| Leak ×10 | The same ×10 | 24–672 |
| Production ×0.5, ×0.25 | For comparison: the reduced-production branches of Experiment 03 | 24–672 |

The build is the 2 nS variant of Experiment 02 (Kv7 conductance 2 nS, steady-state gate of the release). The leak multiplies one entry of the parameter vector of the nuclear-transport block (`passive_TDP_permeability_s_inv`, index 17) and only in the call that computes that block. Ran, the import and export carriers, other cargo, the RNA and ribosome transport block and TDP-43 production are not changed. It is applied through the engine keyword `nuclear_transport_adjustment`; the exact rule is described at the top of [run_experiment.py](run_experiment.py). No file of the package is changed at run time.

Nuclear TDP-43 is the amount of intact TDP-43 (`TDP_U + TDP_P`) multiplied by its nuclear share (`nuclear_intact_TDP_fraction`); cytoplasmic TDP-43 is the same amount multiplied by one minus that share. Aggregates are the sum of the eight aggregate states (`aggregate_fast_*`, `aggregate_slow_*`). TARDBP mRNA in the cytoplasm is state 50 of the assembled model (schema name `effective_TDP_synthesis_capacity`); the nucleus–ribosome block writes the TARDBP mRNA derivative into it.

## Results

### Level at 672 h

Values are the branch divided by the control at the same hour, unless marked otherwise.

| Quantity | Leak ×3 | Leak ×10 | Production ×0.5 | Production ×0.25 |
| --- | ---: | ---: | ---: | ---: |
| Nuclear share of TDP-43 (value; control 0.739) | 0.688 | 0.549 | 0.733 | 0.726 |
| Nuclear TDP-43 | 0.981 | 0.922 | 0.827 | 0.655 |
| Cytoplasmic TDP-43 | 1.256 | 2.142 | 0.852 | 0.698 |
| Total TDP-43 | 1.053 | 1.241 | 0.834 | 0.666 |
| TARDBP mRNA in the cytoplasm | 1.055 | 1.252 | 0.826 | 0.661 |
| TDP-43 aggregates | 1.049 | 1.224 | 0.845 | 0.690 |
| STMN2 mRNA | 0.998 | 0.972 | 0.929 | 0.841 |
| STMN2 protein in the cell body | 0.996 | 0.964 | 0.937 | 0.848 |
| Regrowth support index | 0.9995 | 0.992 | 0.978 | 0.938 |
| Normal KCNQ2 channels on the soma | 0.998 | 0.973 | 0.946 | 0.867 |
| KCNQ2 RNA without exon 5 (value; control 1.00%) | 1.00% | 2.76% | 6.87% | 14.30% |

By 672 h the leak branches have settled: over the last day TDP-43 and STMN2 moved by less than 0.02% of their deficit. The exception is the aggregates, which grow slowly (half time about 150 h) and still add about 0.8% of their deficit per day at the end, as in the production branches.

### Course in time

Leak ×10; values as in the table above:

| Hour | Nuclear share (value) | Nuclear TDP-43 | Cytoplasmic | Total | STMN2 mRNA | KCNQ2 RNA without exon 5 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 (start) | 0.739 | 1.000 | 1.00 | 1.000 | 1.000 | 1.00% |
| 25 | 0.561 | 0.759 | 1.68 | 1.000 | 0.997 | 2.03% |
| 26 | 0.558 | **0.758** | 1.69 | 1.002 | 0.992 | 3.28% |
| 36 | 0.555 | 0.797 | 1.80 | 1.059 | 0.960 | **7.93%** |
| 48 | 0.552 | 0.857 | 1.97 | 1.147 | **0.947** | 6.59% |
| 72 | 0.549 | 0.913 | 2.12 | 1.227 | 0.956 | 3.52% |
| 120 | 0.549 | 0.922 | 2.14 | 1.241 | 0.970 | 2.76% |

1. **The first half hour.** The nuclear share of TDP-43 falls to its new level (half time about 0.5 h) and hardly changes afterwards. Nuclear TDP-43 falls at once: −7% at ×3 and −24% at ×10.
2. **The next two to four days.** The autoregulation of the model responds (half time of the rise of total TDP-43 17–20 h). TARDBP mRNA in the cytoplasm rises by 5% (×3) and 25% (×10), and protein synthesis rises with it. Total TDP-43 rises, and nuclear TDP-43 comes back almost to the control: −1.9% at ×3 and −7.8% at ×10. The cytoplasm pays for it: TDP-43 there is 1.26 and 2.14 times the control.
3. **STMN2 and KCNQ2 follow nuclear TDP-43 with a delay of about one day.** They fall most at 36–64 h (×10: STMN2 mRNA −5.3%, STMN2 protein in the cell body −7.5%, normal KCNQ2 channels on the soma −4.9%, KCNQ2 RNA without exon 5 up to 7.9%) and then recover partly to the levels of the first table.

How the autoregulation works in the model: the precursor and the mature nuclear TARDBP RNA do not change. Nuclear TDP-43 speeds up the decay of TARDBP mRNA in the cytoplasm (a term of the nucleus–ribosome block). With less TDP-43 in the nucleus the mRNA lives longer, and more protein is made. In direction this resembles the known autoregulation of TDP-43 through its own mRNA, but the parameters of this feedback are assumptions of the model, not fitted to human motor neurons.

![Course of the leak branches](results/figure.png)

Blue: control. Orange: leak ×3. Green: leak ×10. Grey dashed: production ×0.5. Full tables: [results/tables.md](results/tables.md); all numbers: [results/summary.json](results/summary.json); hourly course: [results/courses.csv](results/courses.csv).

### Leak and lower production: the same link to STMN2

The STMN2 mRNA formula of the module, with the constant fitted on production ×0.5 in Experiment 03 (control input 1.0389), predicts STMN2 mRNA of the leak branches from their nuclear TDP-43 alone:

| Branch | Nuclear TDP-43 | STMN2 mRNA, computed | STMN2 mRNA, formula |
| --- | ---: | ---: | ---: |
| Production ×0.25 | 0.655 | 0.840509 | 0.840508 |
| Leak ×3 | 0.981 | 0.997939 | 0.997940 |
| Leak ×10 | 0.922 | 0.972243 | 0.972243 |

The difference is at most 2·10⁻⁷. In the model, STMN2 depends only on the amount of TDP-43 in the nucleus, `(TDP_U + TDP_P) × nuclear_intact_TDP_fraction`, not on how TDP-43 got there or left. With the free nuclear TDP-43 of the nuclear-transport block instead, the agreement is worse (error of the deficit at ×10 about 5%), so the input of the STMN2 module is better taken as the first quantity.

Per unit loss of nuclear TDP-43 the leak lowers STMN2 less than lower production does (0.11 and 0.36 against 0.41). The reason is the shape of the formula: the control sits at its upper limit, and the first percent of a loss hardly acts. It is not a separate pathway of the leak.

## Answer

- **A long passive leak through the pore alone hardly empties the model nucleus.** After the first fall, the autoregulation raises synthesis, and nuclear TDP-43 returns to −2% (×3) and −8% (×10). The extra protein accumulates in the cytoplasm (×1.26 and ×2.14), and part of it goes into aggregates (+5% and +22%).
- **In direction this resembles the disease:** the nuclear share falls, TDP-43 accumulates in the cytoplasm, total TDP-43 rises. This differs from lower production, where cytoplasmic TDP-43 falls too.
- **In size it is weaker than the disease.** At ×10 the nucleus loses only 8%, and the lasting loss of STMN2 is 2.8%. The largest losses of STMN2 and KCNQ2 come in the first one to two days. In the model a leak without other damage does not cause a deep loss of nuclear function.
- **Expected before the run and confirmed:** the nuclear share fell within hours; total and cytoplasmic TDP-43 rose; at the same nuclear TDP-43, STMN2 is lost as under lower production. **Not expected:** how strongly the autoregulation restores nuclear TDP-43.

## Numerical checks

- Right-hand side before the runs, at the start state: with factor 1 it is bitwise identical to the native one; with 3 and 10 only the five allowed states change (the free cytoplasmic and nuclear TDP-43 of the nuclear-transport block, its two passive TDP-43 counters and `nuclear_intact_TDP_fraction`); the passive fluxes grow exactly 3 and 10 times; the shift of the nuclear pool equals the expected −5.10·10⁻⁵ and −2.30·10⁻⁴ µM/s.
- All 54 blocks of the two leak branches (27 each) were accepted: largest deviation of the native end-of-block checks 1.91·10⁻⁵ against the limit 5·10⁻⁵, branched-transport balance passed. The leak was applied in every block of these branches and in no other.
- The first state of each leak branch is bitwise equal to the control state at 24 h (all 4,727 states); the same holds for the production branches.
- Compute time of the reference runs: about 2.3 h per leak branch (sum over blocks).
- A partial fresh run with this package (the short check below) reproduced the reference: the leak checks of the right-hand side agree for factors 1, 3 and 10, the leak ×10 samples from 24 to 48 h are identical to the reference, the control from 0 to 24 h is identical to the reference of [Experiment 03](../tdp43-stmn2-recovery/README.md), and all 9 stages are identical bit for bit to the stages of the reference runs (right-hand sides, trajectories, accepted steps, checkpoints, native checks, leak calls). Record labels differ only where a rule is off: the drivers of the reference runs wrote the last value set by an earlier command there, or no leak fields at all. Record: [reproduction.json](reproduction.json).

## Limits

- **The leak factors are scenario values.** The model value 1·10⁻⁵ s⁻¹ is an assumption. A single-point estimate from published data in the research project gave about 7·10⁻⁵ s⁻¹, so ×10 may be closer to normal than to damage.
- **Only a passive leak.** Damage to import and to the Ran gradient is not included; in the baseline Ran regime of the model those perturbations have the wrong sign of effect.
- **No capture of TDP-43 by aggregate seeds.** The substrate of such capture, cytoplasmic TDP-43, doubled here, so a combined leak-and-capture run might give a deeper loss of nuclear TDP-43. That needs a model version with capture.
- **The TARDBP feedback** is a phenomenological assumption without calibration against human motor neurons; how far the nucleus recovers depends directly on its strength.
- One parameter point (Kv7 2 nS, the gate of the release, 23 °C). No calibration against human motor neurons. The corresponding development-plan items remain open; this experiment does not close them.

## Reproduce

Install the [pinned Python 3.12 environment](../../README.md#quick-start) and run from the repository root. `WORK` is a new folder outside the repository; nothing is replaced, every stage writes into its own new folder. The start files are those of Experiment 02.

Short check, about 10 minutes on one core of a desktop computer (leak checks of the right-hand side, control to 24 h, one leak ×10 block 24–48 h):

```bash
python -I -B -X utf8 experiments/tdp43-nuclear-leak/run_experiment.py . experiments/tdp43-kcnq2-threshold/start/checkpoint_rest_2528h.json experiments/tdp43-kcnq2-threshold/start/final_rhs_rest_2528h.npz WORK g2_release 2 -27.3966 11.7788 1 leakrule:1 leakrule:3 leakrule:10 control:24 leak:24:48:10
python -I -B -X utf8 experiments/tdp43-nuclear-leak/extract_reference.py WORK/g2_release NEW_REFERENCE
python -I -B -X utf8 experiments/tdp43-nuclear-leak/check_reproduction.py experiments/tdp43-nuclear-leak/reference NEW_REFERENCE reproduction_new.json
```

Full run of the leak branches (about 5 hours of history on the same computer, plus the control of Experiment 03 when a new `WORK` is used):

```bash
... WORK g2_release 2 -27.3966 11.7788 1 leakrule:1 leakrule:3 leakrule:10 control:672 leak:24:672:3 leak:24:672:10
```

Tables and figure (the control and the production branches are read from the reference of Experiment 03):

```bash
python -I -B -X utf8 experiments/tdp43-nuclear-leak/analyze.py experiments/tdp43-nuclear-leak/reference/g2_release experiments/tdp43-stmn2-recovery/reference/g2_release NEW_RESULTS
```

## Files

| Path | Content |
| --- | --- |
| [run_experiment.py](run_experiment.py) | Experiment 03 driver with the commands `leak:H0:H:FACTOR` and `leakrule:FACTOR` |
| [extract_reference.py](extract_reference.py) | Compact records from a work folder (shared with Experiment 03) |
| [analyze.py](analyze.py) | Tables, summary and figure from compact records |
| [check_reproduction.py](check_reproduction.py) | Comparison of a new run with the reference (shared with Experiment 03) |
| `reference/` | Hourly samples of 30 named states for the two leak branches, block records, start checks and leak checks |
| `results/` | [Tables](results/tables.md), [summary](results/summary.json), [hourly course](results/courses.csv) and the figure |
| [reproduction.json](reproduction.json) | Result of the partial fresh run with this package |
| [provenance.json](provenance.json), [manifest.json](manifest.json) | Sources, checksums and the list of files |

The reference contains hourly samples of selected states, not complete trajectories; the complete block records stay in the research archive.
