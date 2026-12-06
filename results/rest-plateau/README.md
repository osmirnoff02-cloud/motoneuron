# Resting-state milestone: REST-FIX-005

**The specified resting-state criteria passed at model hour 1520.** The original 867 physical-state checks passed earlier, at hour 1352. The last additional failures were glucose inside and outside the neuronal process. Both subsequently passed three consecutive daily windows and their combined 72-hour window.

This report concerns the **REST-FIX-005 working configuration**, with 4,727 states, central Yellen energy settings, Fornasiero turnover, the N1A0G0 resource configuration, somatic amino-acid exchange time 600 s, and amino-acid recovery yield 0.900. It is a later configuration than the executable **v0.8.0** release. The historical v0.8.0 and R3 results have not been reclassified or overwritten.

## Resting-state result

![Resting-state checks, mitochondrial capacity and glucose trends](rest_plateau.png)

**Top:** counts outside the trend or range criteria among the original 867 physical states, separately for daily and pooled 72-hour windows. **Middle:** mitochondrial capacity at daily endpoints in the soma, process and terminal, expressed relative to the model's own reference. The three trajectories nearly overlap. The dashed 95% line is a project criterion. **Bottom:** the two glucose trends that limited final acceptance. The green band is the ±0.1% per day trend criterion; range and consecutive-window checks are also required. Vertical dotted lines mark 1352 and 1520 model hours. These are modeled quantities and project thresholds, not healthy-human measurements.

The figure shows the final 1112–1520 h continuation. The hour labels belong to the accumulated preparation history; earlier parameter revisions are recorded in the historical protocol. They are not a measured maturation time or evidence that an unchanged v0.8.0 neuron reaches this plateau in 1520 h.

| Quantity at 1520 h | Value | Trend over 1448–1520 h |
| --- | ---: | ---: |
| Glucose inside the process | 825.408 µM | +0.08467%/day |
| Glucose outside the process | 913.469 µM | +0.07970%/day |
| Soma mitochondrial capacity | 98.3767% of reference | +0.01673%/day |
| Process mitochondrial capacity | 98.3663% of reference | +0.01684%/day |
| Terminal mitochondrial capacity | 98.3685% of reference | +0.01683%/day |

The pools still change slowly. Passing these finite-window criteria establishes an operational resting plateau for this configuration; it does not establish an exact mathematical equilibrium or a calibrated healthy human motor neuron.

## Acceptance criteria and numerical evidence

- For each assessed physical quantity: absolute linear trend ≤0.1% per day and range ≤1%, using the larger of the absolute mean and `1e-6` in that quantity's native units as the diagnostic scale. Samples are spaced 300 s apart.
- Require **three consecutive 24-hour windows and the combined 72-hour window**. For final acceptance these daily windows end at 1472, 1496 and 1520 h.
- Mitochondrial capacity must remain ≥95% of its reference in all three compartments. Its trend, range and final instantaneous rate must also pass the documented limits. Final instantaneous rates and the complete native sample ranges of the original 867 states were checked separately.
- The extended source audit reports no final failures among 1,842 additional pools, five signal proxies, 175 organelle/ion states or 28 reconstructed spatial levels. Some are overlapping representations; the counts must not be added as independent biological quantities. None of the 200 still-unclassified coordinates exceeded the final diagnostic limits.
- Cumulative bookkeeping counters are expected to increase. They are assessed through accounting and dependency checks, not required to become constant. The original automatic role classification alone is insufficient; see [extended_audit.json](extended_audit.json).
- Normal and stricter calculations of the final day (1496–1520 h) agree across **4,727 coordinates at 358 common native times**. Maximum scaled difference is `8.2866e-9`, below the `3e-5` numerical comparison threshold; mitochondrial-capacity differences are below `3.0e-11` of the reference. Both calculations retain the same pass/fail classifications and pass 577 native accounting/technical checks. These are two tolerance settings, not biological replicates.

Before publication, the saved native blocks were checked against their artifact hashes, state and right-hand-side continuity was checked at their boundaries, daily/pooled physical-state metrics were recomputed, and the saved final-day precision comparison was independently repeated. This was **reanalysis of saved trajectories**, not a new long ODE run. [Verification receipt](verification.json) · [Final-day precision evidence](precision.json) · [Final-window metrics](final_window_metrics.csv).

## Does the plateau recover after a disturbance?

![Recovery of capacity after a small oxidative perturbation](rest_recovery.png)

From the same 1520 h state, two branches received a one-hour change of the native oxidant-input multiplier to 1.05 or 0.95; the matched control stayed at 1.00. All inputs returned to 1.00 afterward. This multiplier also enters mitochondrial damage production in this configuration. It is a model perturbation, not a drug dose or a calibrated human exposure.

The figure shows the **largest remaining capacity difference over the final hour**, divided by that branch's peak difference from its concurrent control. The green band is ≤10% remaining (at least 90% reduction). Lines connect the saved 3-, 7-, 14-, 21- and 28-day assessments; they are not continuous sampled trajectories. The vertical line marks a separate confirmation at day 26. Both signs and all three compartments are shown.

The slowest capacity reached sustained 90% reduction at **618 h (25.75 days)** after removal. The complete criteria, including the other physical readouts and resting windows, were confirmed for both signs at **26 days**, with observation continued to day 28. At day 28, soma capacity was 0.98512744 in the control, 0.98512386 after +5%, and 0.98513102 after −5%. These recovery results are saved follow-up evidence; the publication check below regenerates their summary figure without repeating the three long integrations. [Original protocol](recovery_protocol.json) · [Extension rule](recovery_extension_protocol.json) · [Timing and confirmation](recovery_timing.json) · [28-day assessment](recovery_672h.json).

Recovery is established for this particular perturbation under these criteria. Other electrical or biochemical loads require their own matched-control tests. Whole-model human calibration remains open.

## Reproduce the published figures

From the repository root, using Python 3.12 and the repository's pinned dependencies:

```bash
python -I -B -X utf8 results/rest-plateau/reproduce.py --output outputs/rest-plateau-figures
```

Use a new output directory. This verifies the bundle hashes, rechecks the supplied pass/fail summaries and final-window metrics, and produces both figures plus `summary.json`. The plot inputs are [windows.json](windows.json), [final_72h.csv](final_72h.csv), [final_window_metrics.csv](final_window_metrics.csv) and [recovery.csv](recovery.csv).

**Full simulation replay has a different scope.** This result bundle does not package the later REST-FIX-005 execution environment, complete native trajectories or prepared checkpoint. Running the current `run_model.py` from v0.8.0 will not reproduce this changed configuration. The source fingerprints, recorded configuration, runtime override and original protocol are included to identify the calculation and support a future executable release; no new executable release is claimed here.

The [historical protocol](historical_protocol.json) and [recorded configuration](recorded_configuration.json) retain nominal 3600 s amino-acid exchange entries. The effective **somatic** value is the **600 s runtime override**, recorded in the protocol's `intervention` field: it changes `append_substrates` vector element 8 after construction. Other pathways retain their own settings. [Extracted runtime override](runtime_override.json). Source paths and author suffixes inside provenance are historical identifiers, not runnable paths in this public bundle.

[Runtime source fingerprints](runtime_source_hashes.json) · [Calculation environment](calculation_environment.json) · [Source/export mapping](provenance.json) · [Bundle SHA-256 manifest](manifest.json) · [Selected results](../README.md) · [Project README](../../README.md).
