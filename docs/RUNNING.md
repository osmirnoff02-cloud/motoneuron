# Running and interpreting experiments

## MN01.3

Run one command per process from the repository root with Python 3.12. The report needs only Python. For integration install `requirements-lock.txt` first. Use a fresh directory for each output.

```sh
python -I -B -X utf8 run_mn013.py report
python -I -B -X utf8 run_mn013.py run --output outputs/native
python -I -B -X utf8 run_mn013.py run --background native --current-pa 20 --output outputs/native20
python -I -B -X utf8 run_mn013.py run --background ecl81 --current-pa 20 --output outputs/ecl81-20
```

The default run checks a fresh 10 ms start against the source vector. Other combinations are exploratory starts and run the native audit without that comparison. Choose `--milliseconds` from 10, 20, 100 or 500. The current is constant throughout the interval and takes either 0 or 20 pA. To isolate the effect of the chloride setting, keep duration and current identical. These brief starts do not represent prepared resting neurons. Do not transfer checkpoints between runners.

`summary.json` contains settings, state and link column names, checks and the optional comparison. In `trace.npz`, rows of `state` and `links` follow `time_s`. Use positional indices for duplicated names. Inspect the four modeled STMN2 transit pools after the default run with the following Python snippet.

```python
import json
from pathlib import Path
import numpy as np

folder = Path("outputs/native")
info = json.loads((folder / "summary.json").read_bytes())
indices = [info["link_columns"].index(f"STMN2_transit_{i}") for i in range(1, 5)]
with np.load(folder / "trace.npz", allow_pickle=False) as trace:
    print(trace["time_s"], trace["links"][:, indices])
```

See the [release record](RELEASE_0.12.0.md) for the scope of the ten-profile study. The commands below describe the older interface.

## REST-FIX-005 and Experiments 02–04

[Home](../README.md) · [Resting-state commands](../rest/README.md) · [Experiment index](../experiments/README.md) · [Validation](VALIDATION.md)

Use Python 3.12 and `requirements-lock.txt`. Installation uses the package index; the simulation itself needs no network. Run every command from the repository root. `-I` keeps workstation `PYTHONPATH` entries out of the run. Every output directory must be new, below `outputs/` or outside the repository; no output is replaced or cleaned up automatically.

## Entry points

| Command | What it does | Approximate cost |
| --- | --- | --- |
| `python -I -B -X utf8 verify_package.py` | File hashes, syntax, JSON, documentation links, sensitive-pattern screen; standard library only | Seconds |
| `python -I -B -X utf8 run_rest.py inspect --output DIR` | Builds the model and writes the effective configuration and state layout | About 2 minutes |
| `python -I -B -X utf8 run_rest.py smoke --smoke-seconds 3600 --output DIR` | One-hour ±5 % oxidant pulse and 120 s after its removal, three branches, from the 1520 h checkpoint | About 3 minutes for the first branch (compilation, construction), under 1 minute for each further branch |
| `python -I -B -X utf8 tests/check_smoke.py DIR` | Compares that smoke output with the release reference | Seconds |
| `python -I -B -X utf8 run_rest.py rest --output DIR` | 72 h rest from the 1448 h checkpoint, three daily blocks, verdict against the rest criteria | About 45 minutes on one desktop core |
| `python -I -B -X utf8 run_rest.py recovery --days 28 --output DIR` | Matched control, +5 % and −5 % one-hour pulses, then 28 days of recovery each | Planning estimate: half a day or more |
| `python -I -B -X utf8 run_rest.py prepare --output DIR` | Complete preparation 0–1520 h in 37 stages | Days |
| `python -I -B -X utf8 experiments/tdp43-kcnq2-threshold/run_experiment.py ...` | Experiment 02 stages | See the [experiment](../experiments/tdp43-kcnq2-threshold/README.md) |
| `python -I -B -X utf8 experiments/tdp43-stmn2-recovery/run_experiment.py ...` | Experiment 03 stages | See the [experiment](../experiments/tdp43-stmn2-recovery/README.md) |
| `python -I -B -X utf8 experiments/tdp43-nuclear-leak/run_experiment.py ...` | Experiment 04 stages | See the [experiment](../experiments/tdp43-nuclear-leak/README.md) |

Runs are deliberately single-threaded (the runner sets the BLAS thread variables to 1). Times depend on hardware, competing load and the Numba cache.

## How a run is built

`rest_model.py` is the interface between the runners and the engine in `engine/`:

- **`BuildSettings`** — somatic amino-acid exchange time (600 s by default), oxidant input multiplier, Kv7 conductance and steady-state gate, and a constant somatic current. Each setting enters the model configuration before construction, so the configuration and its fingerprint record it. Nothing is overwritten during a run.
- **`Engine.describe`** — builds a configuration and reports its fingerprint, state schema, column names and baseline.
- **`Engine.port` / `port_checkpoint`** — moves a checkpoint to another build. Only the configuration entries explained by the changed settings may differ (exchange time; Kv7 sections and, if the gate changes, the two Kv7 gate columns of the baseline and the three dependent digests), plus the documented filename and engine changes in `rest/portability.json` and `rest/engine_changes.json`. Every state value is kept; anything else is rejected.
- **`Engine.run_block`** — integrates one block and writes its protocol, inputs, schema, initial and final right-hand sides, trace, checkpoint, configuration, native checks and summary into a new folder.
- **`Hooks`** — solver settings and observation: Jacobian reuse, first step, integration of cumulative counters as increments, a step log, and a stop at the first somatic spike.
- **Rules on the derivative** — a run can pass `derivative_adjustment`, a function that may change the derivative of selected states (Experiment 02 halves the production of the TARDBP precursor RNA this way), `kcnq_current_off`, which sets the Kv7 current to zero in the current equations, and `nuclear_transport_adjustment`, a function that receives the parameter vector of the nuclear-transport block and returns the vector used where that block is computed (Experiment 04 multiplies the passive pore permeability for TDP-43 this way). Experiment 03 uses `derivative_adjustment` with production factors 0.5 and 0.25.

States are addressed by name. The schema contains repeated biological names; `rest_model.column_index` accepts only names that occur once and raises an error otherwise.

## Engine extension points

REST-FIX-005 supports `solver_extension`, `derivative_adjustment`, `kcnq_current_off` and `nuclear_transport_adjustment`. Version 0.11.0 adds `tdp_seeded_capture_schedule` to the host and `Engine.run_block`. It defaults to off. Use one row `[[start_s, end_s, k, active_fraction]]` per block and repeat it to keep capture active across restarts. [Example, output fields and paired regression](RELEASE_0.11.0.md).

The [host record](../rest/host_extension.json) and [configuration changes](../rest/engine_changes.json) retain the earlier edits and the 0.11.0 extension. The reviewed transitions apply in order. The physical layout and tolerances are unchanged.

## Files written by a block

| File | Purpose |
| --- | --- |
| `protocol.json`, `inputs.json` | Effective protocol, build settings and input hashes |
| `schema.json` | Column names and order of the state vector |
| `initial_rhs.npz` | State and complete right-hand side at the start of the block |
| `trace.npz` | Sampled trajectory of all states |
| `final_rhs_0001.npz`, `raw_0001.npz`, `solver_0001.json` | Right-hand side at the end, raw solver output, solver statistics |
| `checkpoint.json` | Final state with time, baseline, schema and configuration fingerprint |
| `config.json` | Effective configuration |
| `checks.json` | The 577 native end-of-block balance and consistency checks |
| `summary.json`, `sources.json`, `completed.json` | Summary, hashes of the engine sources, completion record with all artifact hashes |

A stopped block (for example a threshold probe that ends at the first spike) writes `stopped.json` instead of `completed.json` and has no end-of-block checks.

## Interpreting results

- Compare a perturbed run with a matched control from the same checkpoint and build. The control is not automatically a healthy human reference.
- Compare trajectories with `abs(new-reference)/(1+abs(reference)) <= 3e-5`; bitwise equality is not required across platforms.
- A passing smoke run shows numerical reproducibility over one hour. It does not establish long-term stability or biological validity.
- Scenario values (for example the Kv7 conductances of Experiment 02) are not measurements; report them as scenarios.

## Earlier engines

The 0.8.0 six-topic engine (`run_model.py`), the legacy `run_demo.py` configurations and their documentation remain available at the [v0.9.0 tag](https://github.com/osmirnoff02-cloud/motoneuron/tree/v0.9.0). They are not part of this release.
