# STMN2 delivery and recovery

**Preliminary computational study · 22 December 2026 · MN01.1 S2 Q5, study 4**

[Interactive figures](https://motoneuron.ai/research/stmn2/) · [Daily data](report/daily.csv) · [Results](report/results.json) · [Protocol](data/protocol.json) · [Analysis code](reproduce.py)

Restoring TARDBP precursor input alone brought STMN2 mRNA back to 100.00% of the concurrent control by day 28. Axonal STMN2 reached only **33.33%** while delivery stayed impaired. Restoring both inputs brought it to **99.97%**. This separation is a consequence of the modeled delivery constraint. It motivates measuring both compartments.

This research series started before a separate recovery check had finished. Its recorded status is preliminary and unadmitted. The release engine REST-FIX-005, the [previous STMN2 experiment](../tdp43-stmn2-recovery/) and the numbered release experiments remain unchanged. The analysis below reproduces the findings from compact summaries. Rerunning the integration would also require the original MN01.1 build and native checkpoint, which are outside this package.

No human calibration, irreversible failure criterion, neuronal survival endpoint, drug exposure or QRL-201 efficacy prediction is included.

## The discrepancy with the human cell data

![Full-length RNA time course with approximate poster readings for a different perturbation](report/rna.svg)

**4D · Time course.** We reduced the input of TARDBP precursor to one quarter, leaving delivery unchanged. [Gray et al., MNDS 2021, Fig. 1A](https://www.quralis.com/wp-content/uploads/2023/10/QurAlis-STMN2-Poster-MNDS-2021.pdf) used a 200 nM TDP-43 knockdown ASO in human iPSC-derived motor neurons. The plot readings below are approximate. The repeated [AD/PD 2022 plot, slide 7](https://www.quralis.com/wp-content/uploads/2023/10/ADPD2022-TDP43-Loss-on-STMN2-Expression-et-al.pdf#page=7) counts once. No raw replicates or errors were inferred.

| Day | Model STMN2 mRNA, % | Full-length RNA, approx. % | Model cell body proxy, % | Lysate protein, approx. % |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 92.14 | 63 | 93.01 | — |
| 4 | 84.81 | 38 | 85.15 | — |
| 7 | 82.97 | 29 | 83.03 | 82 |
| 10 | 82.94 | 10 | 82.97 | — |
| 14 | 82.94 | 17 | 82.95 | 8 |
| 21 | 82.93 | 15 | 82.94 | 15 |
| 30 | 82.93 | 27 | 82.93 | — |

The model missed the large RNA–protein separation on day 7 and retained much more RNA and protein on day 14. Model percentages use a simultaneous control of the same age. The poster uses its plotted 100% reference. A dash denotes no reading. The simulated cell body pool and lysate have different scopes. There is no conversion from precursor input to ASO dose or knockdown.

### Equations

On day 14 the model retained 25.00% of TARDBP precursor, 64.38% of synthesis capacity, 64.39% of the soluble intact TDP-43 pool and 64.46% of the nuclear signal. In a separate immunostaining panel (Fig. 1D), whole-cell TDP-43 and STMN2 signals were 23% and 9%. Whole-cell intensity cannot identify nuclear activity.

Two calculations help locate the discrepancy. They describe the active range of this configuration and omit transients. See [diagnose](reproduce.py) and the [settings](data/protocol.json).

1. Let x be the normalized nuclear signal from soluble intact TDP_U + TDP_P multiplied by the intact nuclear fraction. The reference is 0.9232512740 in the model's internal scale. With feedback through RNA decay, the lifetime multiplier is `T(x) = 0.1 + 3.9 / (1 + (3 / 0.9) x^4)`. At x ≈ 0.64464, the quasi-steady estimate `0.25 T(x)` is 0.6438.
2. Under baseline splicing support the relative productive response is `F(x) = (1 + sqrt(K)) sqrt(x) / (sqrt(K) + sqrt(x))`, with K = 26.7733568784. The basal productive fraction is 0.99. F(x) is about 0.82937, close to the saved mRNA ratio of 0.82938. Substituting 0.23 as an illustration gives 0.52373. This substitution has no measured nuclear counterpart here.

This comparison leaves the input mismatch, strength of compensation and sensitivity of RNA processing unresolved. The most useful discriminator would be paired nuclear TDP-43 and full-length and cryptic STMN2 RNA with normalization, replicate counts and uncertainty on days 7, 14 and 21. Persistent overprediction at matched nuclear signal would direct attention to the processing response. A matched time course of protein would test the assumed turnover.

## Restoring production and delivery

![Axonal readout under four restoration schedules](report/return.svg)

**4V · Two inputs.** The first 14 days crossed TARDBP precursor input (1 or 0.25) with the STMN2 delivery parameter (1 or 0.5). Four continuations shared the double deficit at day 14. At that point the axonal proxy was 27.63% of control. On day 28 the same-age ratios were as follows.

| Input restored | STMN2 mRNA | Cell body proxy | Axonal proxy | Support index |
| --- | ---: | ---: | ---: | ---: |
| Neither | 82.93% | 82.93% | 27.62% | 7.93% |
| Production only | 100.00% | 99.98% | 33.33% | 15.51% |
| Delivery only | 82.93% | 82.93% | 82.89% | 92.93% |
| Both | 100.00% | 99.98% | 99.97% | 99.99% |

**4G · Isolated delivery loss.** With TARDBP input maintained, we targeted residual axonal levels of 94%, 85%, 50%, 25% and 0% for 14 days, then restored delivery for 28 days. These targets differ from the delivery multipliers in the protocol. After one day of recovery the internal support index was 99.21%, 97.54%, 79.13%, 60.48% and 56.17%, respectively. By day 42 both axonal and support ratios rounded to 100% for all five. Eight of 30 two-day windows exceeded the interpolation domain, including day 42 in the 25% arm. The continuous model indices remain readable there. No death threshold can be estimated.

**4Zh · Timing.** With both inputs restored, sustained 90% recovery occurred at 32 h 45 min for mRNA, 39 h 45 min for the cell body proxy and 44 h 50 min for the axonal proxy. The conservative regrowth and positive length estimates both reached the criterion at the 72 h observation. Molecular resolution was five minutes and the observation estimates were assessed daily. Neither single return sustained the regrowth criterion through day 28. Support and the fraction regrowing are different readouts.

## Relating STMN2 to regrowth

**4A · Human reference.** [Beccari et al., Fig. 7](https://doi.org/10.1073/pnas.2502294122) and the [source dataset](https://doi.org/10.5281/zenodo.15346391) supply wild-type (WT) and knockout (KO) anchors. Equal weighting of two differentiation percentages gave 64.95% and 24.405% regrowth. Mean positive lengths were 284.33 and 163.96 µm at 24 h, then 448.09 and 226.11 µm at 48 h. The two rescue groups had no known dose on this scale and stayed out of the interpolation. The WT rescue exceeded the upper anchor for regrowth and both lengths. Reproducing anchors provides no independent validation.

**4B · Sensitivity to response shape.** We mapped the time average u of the axonal ratio to each outcome as `(1 − u^p) KO + u^p WT`. Normalize each fate row to unit mass first to accommodate printed rounding. Use the first 24 h for fate and 48 h for positive length and the proportion reaching the chosen distance. The two powers vary independently over 0.5, 1 and 2. The fourth outcome multiplies the regrowing fraction by the conditional reach fraction, a structural opportunity for contact. It cannot demonstrate a functional neuromuscular junction.

K1 counts shape pairs for which each outcome reaches at least 90% of its WT value. The two distances and cutoffs are scenario choices. The lowest passing tested residual for three outcomes was 94%. All four passed across all shapes only at control. Each entry below gives the passing number out of nine at 250 µm and 500 µm.

| Target residual | Three outcomes | Four outcomes |
| --- | --- | --- |
| 100% | 9 / 9 | 9 / 9 |
| 94% | 9 / 9 | 7 / 5 |
| 85% | 4 / 2 | 1 / 0 |
| 50%, 25%, 0% | 0 / 0 | 0 / 0 |

**4E · Separate chip experiment.** In [Gray et al., Fig. 2D](https://www.quralis.com/wp-content/uploads/2023/10/QurAlis-STMN2-Poster-MNDS-2021.pdf) the TDP-43 knockdown arm retained roughly 40% full-length RNA and 44% total stained length. The simulated production arm retained 82.94% RNA. Over model days 13–14 its regrowing fraction ranged from 80.49% to 94.42% of control and its positive length from 86.77% to 96.21%. The chip and model clocks differ. Neither estimate represents total stained length. Do not pool this RNA point with Fig. 1A.

**4Z · Markers.** Motivated by [Hinckley, AD/PD 2022, slides 5 and 8](https://www.quralis.com/wp-content/uploads/2023/10/ADPD2022-Biomarkers-TDP43-Pathology.pdf#page=5), we compared concurrent scenario ranks in seven panels. At day 14 across nine arms, Spearman correlations with conservative regrowth were −0.32 for STMN2 mRNA, +0.35 for cryptic pool change, −0.37 for the body proxy and +1 for the axonal proxy. The latter drives the observation equation. Tiny differences in other markers can be numerical. Panel sizes were 9, 9, 6, 8, 8, 4 and 4 after exclusions. No independent biomarker or biofluid inference follows.

## Reproduce the analysis

From the repository root with Python 3.12, run the following commands. The first two are read-only. The optional third writes to a new directory.

```sh
python -I -B -X utf8 verify_package.py
python -I -B -X utf8 experiments/stmn2-delivery/reproduce.py --check
python -I -B -X utf8 experiments/stmn2-delivery/reproduce.py --output outputs/stmn2-report
```

The check verifies the schedule and rebuilds the two SVGs, daily table, numerical report and [website data](../../website/public/research/stmn2/study.json). [Input and output definitions](METHODS.md) describe record selection, equations, missing windows, sources and limits. The eight labels transliterate the original series in order (A, B, V, G, D, E, Zh, Z). All interventions and thresholds in this study are research assumptions. No study author or company is represented as endorsing this comparison.
