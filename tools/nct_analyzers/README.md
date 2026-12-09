# Nuclear-transport analysis readers

The accepted A1-A3 reader library by Claude (reviewed by Codex) is included separately from the ODE. These modules import no neuron model and start no simulation. `schema.py` checks named columns and passports; `runs.py` validates a result against its checkpoint; `metrics.py` calculates supported transport metrics; `compare.py` compares physical setups, windows and strict pairs.

Run the self-contained synthetic checks from the repository root:

```bash
python -I -B -X utf8 tools/nct_analyzers/tests.py --only 4,7,8,9 --output outputs/nct-analysis-checks
```

The original 18-check historical acceptance used research trajectories that are not bundled. Commands in `analyze.py` for those historical series require those original inputs; they are not default release experiments. For new in-memory model results, use `runs.export_metadata` with the exact layout, facade and host source of that run, its schedules, transport supports and source hashes. Missing evidence remains an explicit limitation or rejection; never edit a checkpoint fingerprint to obtain acceptance.

The GTP budget reader is not validated for the new mitochondrial/resource blocks and must retain `not_supported` there. A requested time window that is not fully covered remains `not_assessed`; a short trace cannot establish 72 h closure or stationarity. For the complete six-topic runtime, use its separate amount-ledger checks and execution receipts.

[Provenance](../../provenance/nct_analyzers.json) · [Release scope](https://github.com/osmirnoff02-cloud/motoneuron/blob/v0.9.0/docs/RELEASE_0.8.0.md)
