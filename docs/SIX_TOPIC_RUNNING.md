# Running the six-topic model (0.8.0)

Use Python 3.12 and a new virtual environment. From the extracted repository root:

```bash
python -m venv .venv
# Windows PowerShell: .\.venv\Scripts\Activate.ps1
# Linux/macOS: source .venv/bin/activate
python -m pip install -r requirements-lock.txt
python -I -B -X utf8 verify_package.py
python -I -B -X utf8 run_model.py --case legacy-C1-G1 --output outputs/smoke
python -I -B -X utf8 run_model.py --case legacy-C1-G1 --checkpoint outputs/smoke/checkpoint.json --output outputs/restart
python -I -B -X utf8 run_model.py --protocol whole --case legacy-C1-G1 --output outputs/whole
python -I -B -X utf8 run_model.py --protocol rest120 --case legacy-C1-G0 --output outputs/rest120
```

Output directories must be new. Compilation can take several minutes on the first run. `smoke` is 5 ms; restart continues for another 5 ms, and `whole` independently covers 10 ms. `rest120` is 120 s. `--tight` selects the accepted tighter tolerances. Each run writes all states, checkpoint, full initial RHS, schema/configuration, actual nopython signatures, summary and execution hashes. `legacy-C1-G1` has competitor 1 µM and positive somatic NDPK capacity supplement 0.003354 µM/s. `legacy-C1-G0` is the corresponding zero-supplement reference used for the R3 120 s comparison. These are scenarios, not inferred human values.

In Python, from the repository root:

```python
from motoneuron.interface import run
result = run(0.005, case="legacy-C1-G1")
continued = run(0.005, case="legacy-C1-G1", checkpoint=result["checkpoint"])
```

Compare the generated outputs with the signed numerical references and the independent whole interval:

```bash
python -I -B -X utf8 tests/check_six_topic.py outputs/smoke --reference R32-S1-smoke
python -I -B -X utf8 tests/check_six_topic.py outputs/restart --reference R32-S1-restart
python -I -B -X utf8 tests/check_six_topic.py outputs/rest120 --reference R3-rest120
python -I -B -X utf8 motoneuron/compare_runs.py outputs/restart outputs/whole
```

The rest check is explicitly a cross-revision numerical comparison; its R3 reference is not a human measurement. The strict-pair checker verifies each execution hash and rejects different implementations or physical configurations.

Use a fresh process for each implementation/revision. Do not mix the retained 0.7.0 `run_demo.py` API and 0.8.0 `motoneuron` modules in one interpreter. The 0.7.0 examples remain a separate legacy configuration. Historical R3 load curves are evidence, not an automatic default run of the new combined revision. See [acceptance scope](RELEASE_0.8.0.md).

## Conservative pre-redox checkpoint migration

Create a compatible 4,715-state parent through the public configuration, migrate it to 4,727 states, and continue in a fresh process:

```bash
python -I -B -X utf8 tests/migrate_checkpoint.py --create-parent --output outputs/parent
python -I -B -X utf8 tests/migrate_checkpoint.py outputs/parent/checkpoint.json --output outputs/migrated
python -I -B -X utf8 run_model.py --case legacy-C1-G0 --checkpoint outputs/migrated/checkpoint.json --output outputs/migrated-restart
```

This uses the verified R3.1 migration algorithm with the exact loaded public host and adapter. It preserves the 101 downstream states and counters, redistributes only the defined parent pools, and rejects inconsistent configuration, downstream metadata or start time. Use the same checkout and configuration for this check: a historical checkpoint with a different configuration or path-dependent provenance is not interchangeable. Do not edit fingerprints to bypass rejection. The positive somatic NDPK smoke/restart test above is separate.

## Optional NEURON replay

The integrated six-topic ODE uses SciPy/Numba and needs no NEURON binary. Legacy independent NEURON replay imports are deferred; no NEURON result is emulated. That separate replay requires NEURON, its Python bindings and locally compiled NMODL mechanisms. The research environment used NEURON 9.0.2. Install from [official NEURON instructions](https://www.neuronsimulator.org/en/latest/install/install_instructions.html).

The optional mechanism sources are provided under `optional-neuron`. For each of its two run directories, run `nrnivmodl` using the toolchain supplied or required by your NEURON installation. With the Windows binary installer, `mknrndll` is another supported build route. Set `ALS_TOOLS_ROOT` to the absolute `optional-neuron` directory; the legacy Windows loader expects `runs/<run-name>/nrnmech.dll`. Other platforms must adapt the legacy loader to their compiled library location. Optional NEURON replay and its platform-specific builds are outside the validated release commands above.
