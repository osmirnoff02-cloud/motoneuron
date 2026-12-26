# Study records and analysis definitions

[Study and interpretation](README.md) · [Input settings](data/protocol.json) · [Observations](data/visits.json) · [Reference values](data/reference.json)

## Protocol and provenance

The series was completed on 26 December 2026 with MN01.3, model build `ea53ba1298ac…`, extended profile, native Kv7 conductance 2 nS. The full build identifier is in the [protocol](data/protocol.json). The model files are those of [release 0.12.0](../../docs/RELEASE_0.12.0.md). The series ran on the research dispatcher, which is not distributed.

For each delivery time constant (2, 4 and 8 hours) the model was first brought to rest with that value. All four arms of a series start from this one resting state. Time zero in this study is that state.

| Input | Control | Deficit | Correction from the start | Correction from 72 h |
| --- | ---: | ---: | ---: | ---: |
| TARDBP transcription, share of baseline | 1 | 0.1 | 0.1 | 0.1 |
| UNC13A correction | 0 | 0 | 1 from hour 0 | 1 from hour 72 |

Visits were at 0, 6, 12, 24, 48, 72, 78, 84, 96, 120, 144, 168 and 240 hours. Between visits the arm advanced with an output and maximum step of 300 s. At each visit two tests started from the saved state and were discarded afterwards, so no test affected the later course of its arm.

- **Terminal train.** Five action potentials imposed at the terminal at 0.1, 0.2, 0.3, 0.4 and 0.5 s of a 0.6 s block.
- **Somatic test.** A current of 101.977 pA at the cell body for 0.5 s. Release follows spikes that travel down the axon.

Both tests used an output step of 0.5 ms and a maximum step of 2.5 ms. In the arm with correction from 72 h, the tests at the 72 h visit already ran with correction on. Over 0.6 s this does not change protein.

The series comprises 426 saved blocks: 3 resting starts, 129 long intervals, 291 stimulus blocks and 3 refined repeats. The long intervals cover 2,664 model hours.

## Equations

The UNC13A branch is [`unc13a.py`](../../mn013/data/neuron-model/unc13a.py). Productive RNA, cell-body protein and terminal protein are relative to their resting values and start at 1. Cryptic RNA starts at 0. It shares the precursor flux of productive RNA and has its own decay. The unavailable vesicle subset starts at 0 and is a fraction of the nominal capacity of the primed pool.

- **Productive share.** `q = min(1, N) · s`, where `N` is intact nuclear TDP-43 relative to the resting reference and `s` is the splicing support of the cell, bounded to 0–1. Correction `c` then gives `q + (1 − q) · c`. With `c = 1` the productive share is 1 whatever the TDP-43 level.
- **RNA.** Productive RNA follows `q` with a half-life of 6 h. Cryptic RNA is produced with the remaining share and decays with a half-life of 1 h.
- **Protein.** Cell-body protein follows productive RNA with a half-life of 24 h. Terminal protein follows cell-body protein with the delivery time constant.
- **Vesicle pool.** Let `u = 1 − terminal protein`, bounded to 0–1. `P` is the primed pool and `B` its unavailable subset, both as fractions of the nominal capacity. Then `dB/dt = u · J + (u · P − B) / τ`, where `J` is the priming flux and `τ` the priming time constant of the host model. `u · P` is a target for `B`, linear in protein. It is not an identity: at a release `P` falls and `B` does not jump. Release draws on `P − B` only. The calcium trigger is unchanged.

These rates and the linear target of the pool rule are scenario inputs. None was fitted to the data cited here.

## Records

[`data/visits.json`](data/visits.json) holds one row per delivery time, visit and arm: 156 rows. Each row gives the state before the tests (productive and cryptic RNA, cell-body and terminal protein, available and unavailable vesicles), the expected vesicles released by each of the five terminal pulses, and for the somatic test the spike counts, the spike times at the cell body and in the axon, and the release at each spike. At hour 0 the 4-hour series does not record the vesicle counts separately.

[`extract.py`](extract.py) documents how this file was derived from the archived series report. It checks the report hash, the visit schedule, the pulse times and that the stored sums equal the pulse values. The report itself is outside this package.

Release is in expected vesicles, labeled in the model as acetylcholine quantal equivalents. The published values are excitatory postsynaptic currents in nA, recorded in autaptic cultures. The two cannot be converted into each other.

## Analysis

[`reproduce.py`](reproduce.py) divides every treated value by the control value of the same series and visit. It recomputes the four ratios stored in the archive (cell-body protein, terminal protein, first-pulse release, five-pulse release) and requires exact equality with the stored values. It adds productive RNA, release in the somatic test and the shift of the somatic spike times against the control.

**Recovery rule.** A deficit must be documented at the intervention: the ratio at 72 h is at most 0.9. A readout has recovered when two successive visits lie in the band (0.9, 1.1], above 0.9 and at most 1.1. The first of the two is reported. A readout that never meets this is right censored at the last visit. The rule was fixed before the series ran.

| Readout | First visit inside the band | Hours after correction |
| --- | ---: | ---: |
| Productive RNA | 96 | 24 |
| Cell-body protein | 120 | 48 |
| Terminal protein | 144 | 72 |
| First-pulse release | 144 | 72 |
| Five-pulse release | 144 | 72 |
| Release in the somatic test | 144 | 72 |

The same visits hold for delivery times of 2, 4 and 8 hours. Visits are 12 hours apart at 84–96 h and 24 hours apart at 96–168 h.

**Spike timing.** Every somatic test produced four spikes at the cell body and four in the axon. In the arms with reduced TARDBP the fourth spike came up to 9.32 ms earlier than in the control, on day 10. The three treated arms agreed within 0.00001 ms at every visit, so the shift does not depend on UNC13A correction. Its cause was not analyzed.

**Static illustration.** For a protein share `U`, the published relation `Y = M / (1 + (K / U)^n)` is divided by its value at `U = 1`. The fits are `K = 0.25, n = 1.9` for the readily releasable pool and `K = 0.19, n = 2.6` for the evoked current. The values are rounded to six decimals. This is arithmetic on a published curve. The curve comes from mouse hippocampal neurons and does not calibrate a human motor terminal.

## Numerical checks

- **Integration.** BDF with relative and absolute tolerances of 1e−8 and 1e−10. Each saved block passed the balance checks of the model before it was accepted.
- **Control stability.** Across the 13 visits the control values of each series vary by less than one part in 100 million.
- **Restart.** For each delivery time, a 40 ms terminal block with two pulses was run directly and as two restarted halves. States and release agreed within a relative tolerance of 1e−6 plus an absolute tolerance of 1e−7. Pulse times agreed within 1e−8 s, with no relative term.
- **Refined repeat.** The terminal train of the delayed arm at 72 h was repeated with tolerances of 1e−9 and 1e−11 and half the maximum step. No pulse differed by more than 3.2e−8 expected vesicles.
- **Solver configurations.** The long intervals were not all integrated with the same solver configuration. Three configurations were used in total. The 36 control intervals used a configuration for quiet intervals. Of the treated intervals, 30 used the default configuration and 63 a third one. As a result, all 108 comparisons of a treated arm with control after hour 0 mix configurations. The deficit arm and the arm corrected from the start share a configuration at 36 of 36 visits. The deficit arm and the arm corrected from 72 h share one at 20 of 21 visits after 72 h. The exception is delivery 4 h at 240 h. Up to 72 h these two arms are the same saved blocks.
- **Measured difference between configurations.** One six-hour interval of the deficit arm was integrated with two of the three configurations. Across 2,879 physical variables at 142 time points the largest scaled difference was 1.2e−6 against a limit of 1e−5. This check does not cover the 240-hour horizon or the stimulus blocks. The reported effects are tens of percent, but their margin over solver differences is demonstrated only for that interval.

The equations, tolerances and acceptance criteria were the same in every configuration.

## Sources

| Source | Used for | Read |
| --- | --- | --- |
| [Keuss et al., Nature 2026](https://doi.org/10.1038/s41586-026-11256-2) | UNC13A protein time course (Fig. 1f), motor neuron batches (Fig. 4d, Extended Data Fig. 10k), treatment schedule | Full text, Methods, Source Data, Supplementary Table 3 |
| [Zarebidaki et al., J. Neurosci. 2020](https://doi.org/10.1523/JNEUROSCI.1922-20.2020) | Saturating relation between Munc13-1 and release (Fig. 5F–H) | Full text |

In the motor neuron cultures both oligonucleotides were first applied on day 45 after plating, then weekly for three weeks. Recordings followed one week after the last application. Batch values in [`data/reference.json`](data/reference.json) are means over cells from the published source data. Rows of the two sheets were matched in listed order.

## Limits

- No human calibration. Half-lives, delivery times and the pool rule are assumptions.
- The model has one terminal and no muscle fiber, synapse loss or cell death.
- TARDBP transcription at 10% is one fixed input. The resulting nuclear TDP-43 course comes from the autoregulation of the model and was not matched to any knockdown.
- Correction acts at once and completely.
- Recovery times are resolved to the visit spacing.
- One model profile, one Kv7 setting and one resting state per delivery time. No replicate with perturbed parameters was run.
