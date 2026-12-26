# UNC13A splice correction after a deficit

**Computational study · 26 December 2026 · MN01.3, the model of release 0.12.0**

[Interactive figures](https://motoneuron.ai/research/unc13a/) · [All visits](report/visits.csv) · [Results](report/results.json) · [Protocol](data/protocol.json) · [Methods and limits](METHODS.md) · [Analysis code](reproduce.py)

With TARDBP transcription held at 10% of baseline, UNC13A protein at the axon terminal fell to 76.6% of control after 72 hours and to 39.4% after 10 days. Release over five terminal pulses fell with it, to 39.7%. Full correction of UNC13A splicing imposed at 72 hours brought release back to **88.9%** of control two days later, **94.4%** after three days and **99.6%** by day 10. TARDBP transcription stayed reduced throughout. Correction from the start prevented the deficit.

**Release follows protein here by construction.** In the model, the share of primed vesicles that cannot be released moves toward the missing share of terminal UNC13A. This target is linear in protein and has no reserve. Three assumed time constants set how fast protein returns. The simulation shows how these delays combine. It cannot show whether restored protein restores release in human motor neurons.

The model has no human calibration. "Correction" sets the productive share of UNC13A RNA to 1 from the chosen hour. No antisense oligonucleotide, dose, uptake or toxicity is modeled. Release is reported as expected vesicles. There is no muscle fiber and no loss of synapses.

## Protocol

Four arms start from the same resting state and are compared with the control at the same hour.

| Arm | TARDBP transcription | UNC13A splice correction |
| --- | ---: | --- |
| Control | 100% | none |
| Deficit | 10% | none |
| Correction from the start | 10% | full, from hour 0 |
| Correction from 72 h | 10% | full, from hour 72 |

Each arm was examined at 13 visits between 0 and 240 hours. Every visit ran two short tests from the saved state. The first imposed five action potentials at the terminal, 100 ms apart. The second injected 101.977 pA at the cell body for 0.5 s, so that release followed spikes traveling down the axon. The whole series was repeated with terminal delivery time constants of 2, 4 and 8 hours. Values below use 4 hours unless stated.

## Results

![Release over five terminal pulses as a percentage of control for the three treated arms](report/release.svg)

All values are percentages of the concurrent control.

| Hours | Productive RNA | Cell-body protein | Terminal protein | Five-pulse release | Terminal protein, no correction | Five-pulse release, no correction |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 88.4 | 97.7 | 98.5 | 98.6 | 98.5 | 98.6 |
| 48 | 69.2 | 87.5 | 89.5 | 89.6 | 89.5 | 89.6 |
| 72 | 56.1 | 74.5 | 76.6 | 76.8 | 76.6 | 76.8 |
| 78 | 78.0 | 73.5 | 74.2 | 74.5 | 73.4 | 73.7 |
| 84 | 89.0 | 75.2 | 74.4 | 74.7 | 70.4 | 70.6 |
| 96 | 97.3 | 80.8 | 79.0 | 79.2 | 64.7 | 65.0 |
| 120 | 99.8 | 90.0 | 88.7 | 88.9 | 55.5 | 55.8 |
| 144 | 100.0 | 95.0 | 94.3 | 94.4 | 49.1 | 49.4 |
| 168 | 100.0 | 97.5 | 97.2 | 97.2 | 44.9 | 45.2 |
| 240 | 100.0 | 99.7 | 99.6 | 99.6 | 39.4 | 39.7 |

The first four value columns describe correction from 72 h. The last two describe the deficit arm.

- **Release kept falling for 6–12 hours after correction.** RNA recovered first. Protein made before the correction was still being lost faster than new protein arrived. The lowest value was 74.5% at 78 h. With 8-hour delivery it was 75.4% at 84 h.
- **Release returned above 90% between two and three days after correction.** The band runs from above 90% to 110% of control. Cell-body protein was first inside it at 120 h, with 90.01%. Terminal protein and release were first inside it at 144 h. Visits were 24 hours apart at that stage, so the crossing time is known only to that resolution.
- **Delivery time changed little.** Across 2, 4 and 8 hours, release at 120 h was 89.5%, 88.9% and 87.4%. The first visit inside the band was the same.
- **The deficit scaled the vesicle pool and left the pattern of release unchanged.** The ratio of the second to the first pulse stayed between 0.891 and 0.893 in every arm. The model changes the releasable pool and leaves the calcium trigger unchanged, so this follows from its structure.
- **Spike count did not change. Spike timing did.** The somatic test produced four spikes at the cell body and four in the axon in every arm at every visit. In the three arms with reduced TARDBP the spikes came progressively earlier. On day 10 the fourth spike came 411.3 ms into the test, against 420.6 ms in the control. The shift was the same with and without UNC13A correction, to within 0.00001 ms. Release during these spikes followed the same course as in the terminal test: 39.7% of control on day 10 without correction and 99.9% with correction from 72 h.
- **Correction from the start matched the control.** Terminal protein was identical and five-pulse release stayed within 2 parts in 10 million. In the somatic test, release was 0.27% above control on day 10, when the spikes also came earlier. We have not analyzed the cause.

At 144 h the five pulses released 40.6 expected vesicles without correction, 77.6 with correction from 72 h and 82.2 in the control.

![UNC13A at the terminal as a percentage of control for the three treated arms](report/protein.svg)

## Comparison with human neuron data

Three of the four arms have a counterpart in [Keuss et al., Nature 2026](https://doi.org/10.1038/s41586-026-11256-2), who studied human iPSC-derived neurons: control, loss of TDP-43, and loss of TDP-43 with an UNC13A splice-correcting oligonucleotide given from the start. In both the experiments and the simulation, correcting UNC13A splicing increased synaptic output while TDP-43 stayed low. The differences matter more than the agreement.

| | Keuss et al. | This simulation |
| --- | --- | --- |
| Start of correction | Together with TDP-43 knockdown in the motor neuron cultures | From hour 0, and from hour 72 after a deficit had formed |
| TDP-43 perturbation | Protein degradation or knockdown | TARDBP transcription set to 10% |
| UNC13A protein on day 10 | 1.9% of the start in cortical-like neurons (Fig. 1f, two replicates) | 39.4% of control at the terminal |
| Functional readout | Evoked excitatory postsynaptic current in autaptic cultures, nA | Expected vesicles released at a modeled motor terminal |

**Correction after a deficit has no experimental counterpart in that study.** The delayed arm is a prediction awaiting a matching measurement.

**Protein and current did not track one-to-one in every batch.** In the motor neuron data, each batch provides UNC13A protein (Extended Data Fig. 10k) and evoked currents (Fig. 4d). We matched the rows in listed order. Protein and currents come from the same differentiation batch but from different cells.

| Batch | Condition | UNC13A protein, % of control | Mean evoked current, % of control | Cells |
| ---: | --- | ---: | ---: | ---: |
| 1 | Knockdown | 4.5 | 15.2 | 10 |
| 1 | Knockdown + correction | 94.2 | 44.3 | 11 |
| 2 | Knockdown | 8.4 | 71.5 | 8 |
| 2 | Knockdown + correction | 252.3 | 101.4 | 7 |
| 3 | Knockdown | 36.3 | 32.1 | 12 |
| 3 | Knockdown + correction | 166.7 | 110.4 | 7 |

Three batches cannot define the relation between protein and current. They do show that the linear rule in the model is untested for human neurons.

## What the linear rule leaves open

In mouse hippocampal neurons with graded Munc13-1 knockdown, [Zarebidaki et al., 2020](https://doi.org/10.1523/JNEUROSCI.1922-20.2020) found a saturating relation. The readily releasable pool reached half its maximum at 25% of normal Munc13-1, and the evoked current at 19%. Applying their published fits to the simulated protein levels gives a much smaller deficit. This is arithmetic on the reported curves. It involved no model run.

| Terminal UNC13A in the simulation | Linear rule of the model | Saturating pool (mouse fit) | Saturating evoked current (mouse fit) |
| --- | ---: | ---: | ---: |
| 76.6% at 72 h | 76.6% | 95.8% | 98.7% |
| 39.4% on day 10 | 39.4% | 75.4% | 88.1% |

The mouse curves describe the pool and the evoked current in hippocampal neurons. They do not describe release over a train at a human motor terminal. They support a hypothesis: with a similar reserve, the same loss of protein would cost less release than simulated here. By these static estimates there would be little to restore at 72 hours. We have not shown that the simulated deficit is an upper bound. The protein time course itself does not depend on the rule.

Other limits:

- **Comparisons with control mix solver settings.** Long control intervals were integrated with a configuration for quiet intervals. The treated arms used two other configurations. All 108 comparisons with control after hour 0 are affected. A direct check covers one pair of configurations over a single six-hour interval. [Details](METHODS.md#numerical-checks).
- **Correction is instantaneous and complete.** A real oligonucleotide acts more slowly and less completely.
- **Time constants are scenario inputs.** RNA half-lives of 6 h and 1 h, a protein half-life of 24 h and delivery times of 2–8 h were not fitted to any measurement.
- **One model profile and one resting state per delivery time.** We did not vary the depth of the TARDBP reduction or the hour of correction.

## Questions for experimental comparison

1. If a splice-correcting oligonucleotide is started after UNC13A protein has already fallen, how quickly do protein and evoked responses return?
2. How do terminal UNC13A, the readily releasable pool and evoked responses relate in human neurons when measured in matched cultures at the same time points?
3. Does the size of the releasable pool scale linearly with synaptic UNC13A, or is there a reserve?

## Reproduce the analysis

From the repository root with Python 3.12, run the following commands. The first two are read-only. The optional third writes to a new directory.

```sh
python -I -B -X utf8 verify_package.py
python -I -B -X utf8 experiments/unc13a-splice-correction/reproduce.py --check
python -I -B -X utf8 experiments/unc13a-splice-correction/reproduce.py --output outputs/unc13a-report
```

The check verifies the schedule and the saved ratios and recovery times, then rebuilds the table, the numerical report, both figures and the [website data](../../website/public/research/unc13a/study.json). The integration itself needs the research dispatcher and native checkpoints, which are outside this package. The [UNC13A equations](../../mn013/data/neuron-model/unc13a.py) are part of release 0.12.0.

This is an independent analysis of published figures and source data. No endorsement by the cited groups is implied.
