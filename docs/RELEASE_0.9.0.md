# Motoneuron 0.9.0 — executable resting-state experiment

This release makes the REST-FIX-005 result reproducible from supplied checkpoints and provides the complete preparation protocol. The preceding result-only update reported a resting plateau but did not include its runnable engine. The new `run_rest.py` supplies that missing execution path.

- Frozen calculation sources, pinned dependencies and an explicit effective configuration: **somatic amino-acid exchange 600 s; recovery yield 0.900**.
- Original, checksum-identified checkpoints at **1448 h** and **1520 h**, with native schema, baseline and configuration. Publication metadata conversion preserves every state and physical parameter.
- A ready **1448–1520 h rest verification** and a matched **one-hour ±5% oxidant / control experiment**, with 28 days of recovery, numerical pass/fail criteria and readout plots.
- An executable **0–1520 h preparation history**, with 37 stages and 761 linked original blocks. Exchange changes from 3600 s to 600 s at hour 728; amino-acid recovery yield remains 0.900. Only the numerical profile changes at 1352 h.

[Commands, estimated runtimes, tolerances and checkpoints](../rest/README.md) · [Results](../results/rest-plateau/README.md) · [Source provenance](../rest/source_provenance.json)

## Verification scope

The machine-readable [release validation record](../rest/release_validation.json) distinguishes fresh execution from reanalysis of saved trajectories and records the actual times and comparison errors.

The packaging checks cover the complete state and right-hand side, real Numba JIT, native balances, checkpoint continuation, the final three-day rest experiment, and one-hour pulses followed by short withdrawal runs from an independent directory. The exported criteria are additionally exercised against the original complete 28-day recovery trajectories. The original 0–1520 h checkpoint ancestry and consumed-source hashes are verified.

**The full 1520-hour preparation and all 28 recovery days were not newly integrated during packaging.** Their executable protocols are supplied; the release does not label saved-reference checks as new integrations. A short pulse/restart test does not establish long-term recovery. Historical recovery first satisfied the complete criteria at day 26 and was observed through day 28.

## Interpretation and retained limitations

The specified working configuration passes finite-window resting criteria: three consecutive daily windows and the pooled 72 h. Mitochondrial capacity ends near 98.4% of reference in all three compartments. Small residual drift remains. The 0.1%/day trend limit, 1% range limit, 95% capacity floor and recovery thresholds are project choices, not a measured healthy-human reference.

The ±5% oxidant experiment supports recovery only for that defined input, starting state and observation interval. It does not establish stability under arbitrary loads, treatment efficacy, or whole-model human calibration. The selected readout groups overlap; cumulative counters need not be constant, and unclassified states are not certified by the selection.

This is a user-requested reproducibility publication associated with **N06.2.4 and N17.1.3**. Publication does not close their remaining scientific criteria or other deferred research tasks. Later TDP-43 working-tree changes are excluded from this frozen engine. The retained 0.8.0 engine, its calcium experiment, earlier R3 load/fuel results and their limitations retain their original version attribution. Previous tags, licensing and authorship are unchanged.
