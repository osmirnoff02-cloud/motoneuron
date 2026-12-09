# Parameter inventory

[Home](../README.md). Codex, 2026-11-13.

[JSON](registry.json) retains structured numeric values and code provenance; [CSV](registry.csv) is a readable flat view. This is a filtered export of the canonical local registry, restricted to entries with a source in the exported runtime. Correspondence/contact fields were excluded. The description and unit labels are in English. The original registry hash is in the JSON.

The inventory is not a complete certificate of calibration: implicit constants may not be captured, units can remain unresolved and historical grids are not active defaults. The selected C08 declaration is in `data/2026-11-13-joint-kcnq-pump-v2/declared_candidates.json`; list index 8 is C08. Actual reconstructed options are recorded in each run's configuration. Do not edit generated CSV and JSON independently.

## Experimental data requests

[English invitation and all 43 groups](../DATA_REQUESTS.md) · [Catalogue of 1,044 records](data_requests.json). This wider snapshot includes unbundled research branches and protocol/optimization entries. It supplements, rather than replaces, the released-runtime inventory.


[Current waveform stage](https://github.com/osmirnoff02-cloud/motoneuron/blob/v0.9.0/docs/WAVEFORM_STAGE_0.5.0.md).


0.6.0 supplement: [seven effective-gate search bounds and active factors](phase_ranges.json). These supplement the historical inventory; they are not human calibration.


0.7.0 supplement: [amino-acid/GSH recycling and NADPH supply scenario ranges, active values and needed measurements](redox_assumptions.json). Scenario grids, not measured human intervals; needed: same-culture labelled Cys/Glu/Gly and GSH pulse-chase, soma/axon GSH/GSSG, NADPH/NADP and glucose/PPP flux in healthy human iPSC motor neurons.
