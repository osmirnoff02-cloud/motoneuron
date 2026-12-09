# Experiment 02: tables

Model calculation on Motoneuron 0.9.0 from the 2528 h rest state; one parameter set per variant.

## g2_release (Kv7 conductance 2 nS)

- control: 29 accepted history blocks to 672 h; largest native check 1.86e-05; blocks above 5e-5: none; not used: none
- reduced TDP-43 production: 27 accepted history blocks to 672 h; largest native check 1.42e-05; blocks above 5e-5: none; not used: none

| Hour | Nuclear TDP-43, loss/control | Intact TDP-43, loss/control | Nuclear share, control / loss | KCNQ2 RNA without exon 5, control % / loss % | Normal soma channels, loss/control | STMN2 mRNA, loss/control | Soma voltage, loss − control, mV |
|---|---|---|---|---|---|---|---|
| 24 | 1.0000 | 1.0000 | 0.7387 / 0.7387 | 1.00 / 1.00 | 1.0000 | 1.0000 | +0.0000 |
| 48 | 0.8964 | 0.8995 | 0.7387 / 0.7361 | 1.00 / 2.82 | 1.0020 | 0.9873 | -0.0030 |
| 72 | 0.8395 | 0.8454 | 0.7387 / 0.7335 | 1.00 / 5.91 | 0.9859 | 0.9578 | +0.0134 |
| 168 | 0.8270 | 0.8336 | 0.7386 / 0.7328 | 1.00 / 6.86 | 0.9490 | 0.9290 | +0.0584 |
| 336 | 0.8269 | 0.8335 | 0.7386 / 0.7327 | 1.00 / 6.87 | 0.9460 | 0.9286 | +0.0621 |
| 504 | 0.8269 | 0.8335 | 0.7386 / 0.7327 | 1.00 / 6.87 | 0.9459 | 0.9286 | +0.0623 |
| 672 | 0.8269 | 0.8335 | 0.7386 / 0.7327 | 1.00 / 6.87 | 0.9459 | 0.9286 | +0.0623 |

| Hour | Control: channel working / Kv7 off, pA | Loss: channel working / Kv7 off, pA | Loss − control, channel working | Kv7 part, control / loss, pA | Largest check |
|---|---|---|---|---|---|
| 24 | 11.794 / 9.317 | — | — | 2.477 / — | 1.4e-05 |
| 72 | 11.794 / 9.317 | 11.765 / 9.328 | -0.029 pA (-0.25 %) | 2.477 / 2.437 | 1.4e-05 |
| 168 | 11.794 / 9.317 | 11.677 / 9.320 | -0.117 pA (-0.99 %) | 2.477 / 2.357 | 1.4e-05 |
| 336 | 11.794 / 9.317 | 11.677 / 9.320 | -0.117 pA (-0.99 %) | 2.477 / 2.357 | 1.4e-05 |
| 672 | 11.794 / 9.317 | 11.677 / 9.320 | -0.117 pA (-0.99 %) | 2.477 / 2.357 | 1.5e-05 |

Figure: `course_g2_release.png`.

## g5_release (Kv7 conductance 5 nS)

- control: 29 accepted history blocks to 672 h; largest native check 1.61e-05; blocks above 5e-5: none; not used: none
- reduced TDP-43 production: 27 accepted history blocks to 672 h; largest native check 1.42e-05; blocks above 5e-5: none; not used: none

| Hour | Nuclear TDP-43, loss/control | Intact TDP-43, loss/control | Nuclear share, control / loss | KCNQ2 RNA without exon 5, control % / loss % | Normal soma channels, loss/control | STMN2 mRNA, loss/control | Soma voltage, loss − control, mV |
|---|---|---|---|---|---|---|---|
| 24 | 1.0000 | 1.0000 | 0.7386 / 0.7386 | 1.00 / 1.00 | 1.0000 | 1.0000 | +0.0000 |
| 48 | 0.8964 | 0.8995 | 0.7386 / 0.7361 | 1.00 / 2.82 | 1.0020 | 0.9873 | -0.0062 |
| 72 | 0.8395 | 0.8454 | 0.7386 / 0.7334 | 1.00 / 5.91 | 0.9859 | 0.9578 | +0.0277 |
| 168 | 0.8269 | 0.8336 | 0.7385 / 0.7327 | 1.00 / 6.86 | 0.9490 | 0.9290 | +0.1210 |
| 336 | 0.8269 | 0.8335 | 0.7385 / 0.7326 | 1.00 / 6.87 | 0.9460 | 0.9286 | +0.1287 |
| 504 | 0.8269 | 0.8335 | 0.7385 / 0.7326 | 1.00 / 6.87 | 0.9459 | 0.9286 | +0.1291 |
| 672 | 0.8269 | 0.8335 | 0.7385 / 0.7326 | 1.00 / 6.87 | 0.9459 | 0.9286 | +0.1293 |

| Hour | Control: channel working / Kv7 off, pA | Loss: channel working / Kv7 off, pA | Loss − control, channel working | Kv7 part, control / loss, pA | Largest check |
|---|---|---|---|---|---|
| 24 | 12.981 / 7.364 | — | — | 5.617 / — | 1.4e-05 |
| 72 | 12.981 / 7.364 | 12.922 / 7.360 | -0.059 pA (-0.45 %) | 5.617 / 5.562 | 1.4e-05 |
| 168 | 12.981 / 7.364 | 12.732 / 7.355 | -0.249 pA (-1.92 %) | 5.617 / 5.377 | 1.4e-05 |
| 336 | 12.981 / 7.364 | 12.717 / 7.360 | -0.264 pA (-2.03 %) | 5.617 / 5.357 | 1.4e-05 |
| 672 | 12.981 / 7.364 | 12.703 / 7.360 | -0.278 pA (-2.14 %) | 5.617 / 5.342 | 1.7e-05 |

Figure: `course_g5_release.png`.

