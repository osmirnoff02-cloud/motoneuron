# Agent instructions

These rules apply to every coding agent working in this repository, including Claude and Codex. Read them before changing anything.

Motoneuron is a published research model of a motor neuron in the context of ALS. Its value depends on three things staying true: results are reproducible byte for byte, historical records are never silently altered, and no text claims more than the evidence supports. Most pitfalls below are ways of breaking one of those.

Release 0.12.0 adds an isolated MN01.3 example in `mn013/` with `run_mn013.py`. See [the release record](docs/RELEASE_0.12.0.md). The repository retains REST-FIX-005 in `engine/`, driven through `rest_model.py` and `run_rest.py`. The earlier 0.8.0 six-topic engine, the legacy `run_demo.py` configurations and the records of stages 0.3–0.8 are at the v0.9.0 tag; do not restore them into this tree.

## Before you start

- Another agent may be editing this working tree at the same time. Run `git status` first and treat uncommitted changes you did not make as someone else's work in progress.
- Never revert, stash, reset, or check out over changes you did not make. Stage exact paths; never use `git add -A` or `git add .`.
- If a file you need is being changed by someone else, say so and ask rather than overwriting it.
- Do not commit, push, tag, or publish a release unless the owner asks. The repository is public.
- Never rewrite Git history. The licence boundary refers to the 0.1.2 commit by hash.

Before editing, read the guides for the area you’re changing. Start with the relevant row below and read the local README if there is one.

| Area | Read first |
| --- | --- |
| Model equations, parameters, or state layout | [Model](docs/MODEL.md), [Assumptions](docs/ASSUMPTIONS.md) |
| Runner, experiment interface, or experiment definitions | [Running guide](docs/RUNNING.md), [Resting-state experiments](rest/README.md) and [Experiment index](experiments/README.md) |
| Package integrity, release records, or archived results | [Provenance](provenance/README.md) and [Validation](docs/VALIDATION.md) |

If a guide, the implementation, and a reference result disagree, identify the discrepancy before relying on any of them for the change.

## Running the model

- Use Python 3.12 and `requirements-lock.txt` only. Do not upgrade, add, or unpin dependencies; numerical references depend on the exact versions.
- Supported entry points: `run_mn013.py`, `run_rest.py` and the experiment drivers under `experiments/`. Invoke them as `python -I -B -X utf8 ...` from the repository root.
- Write experiments against `rest_model.py` (build settings, hooks, `derivative_adjustment`, `kcnq_current_off`, `nuclear_transport_adjustment`, `Engine.port`). Do not replace engine functions at run time, intercept the solver, or read caller frames.
- Do not run scripts inside `engine/data/` directly. Many are historical: they expect files that are not in the package, and some write result files next to themselves.
- `--output` must be a directory that does not exist yet, below `outputs/` or outside the repository. Reusing a name fails. Never delete an earlier output to free the name; pick a new one.
- Know the cost before launching a run:

| Run | Approximate cost |
| --- | --- |
| `run_rest.py inspect` | About 2 minutes |
| `run_rest.py smoke --smoke-seconds 3600`, three branches | About 5 minutes |
| `run_rest.py rest` (72 h) | About 45 minutes on one core |
| `run_rest.py recovery`, `prepare`; full Experiments 02–04 | Many hours to days; never start these unless asked |

- Runs are deliberately single-threaded. Do not raise thread limits or parallelise the solver to save time.
- NEURON is optional and not installed. Never emulate it or fabricate its output.

Exact commands and expected results are in the [running guide](docs/RUNNING.md), the [resting-state instructions](rest/README.md) and the [experiment index](experiments/README.md).

## Verification

Run the checks that cover the change. If several rows apply, run the checks from each. See the [CI workflow](.github/workflows/verify.yml) for the automated checks.

| What changed | What to run |
| --- | --- |
| Any packaged file, including documentation | Update the affected manifest entries, then run `python -I -B -X utf8 verify_package.py`. |
| Engine code, model inputs, `rest_model.py`, `run_rest.py` or numerical behavior | Run `run_rest.py smoke --smoke-seconds 3600` and `tests/check_smoke.py` on its output. If the change concerns behavior the smoke run does not exercise, use the relevant documented regression and follow the run limits above. |
| Experiment driver (02, 03 or 04) | Run the short check of the experiment README and compare with the experiment reference using its `check_reproduction.py`. |

Rules that follow from this:

- A passing smoke test shows the integration is numerically reproducible over one hour. It says nothing about biology or long-term stability, so never report it as validation of the model.
- Never loosen a tolerance in `tests/`, `rest/` or an experiment driver to make a check pass. Find the cause.
- Never regenerate a reference file in `rest/`, `results/` or an experiment folder to match new output. A reference changes only when the owner decides the model changed, and the record must state the commit, platform, and reason.
- Small floating-point differences between platforms are expected. Compare with the recorded tolerances, never with bitwise equality across platforms.
- Report what you actually ran. If you skipped a long run, say so.

## The package manifest

`provenance/package_manifest.json` lists every file in the repository except itself, with its byte size and SHA-256. `verify_package.py` fails on any mismatch.

- Any edit to any listed file, including documentation, breaks verification until its manifest entry is updated. Update the entry in the same change.
- Add an entry for every new file and remove the entry for every deleted one. Entries are sorted by path, ignoring case.
- There is no generator script in the repository. Recompute `bytes` and `sha256` from the file on disk, and touch only the entries for files you changed.
- If another agent has uncommitted manifest changes, commit only your own entries and leave theirs in the working tree.
- Never edit a hash to hide a change you cannot explain. An unexpected mismatch means a file changed that should not have.
- The manifest uses CRLF line endings and two-space indentation. Keep both.

`verify_package.py` also rejects broken relative Markdown links, absolute Windows user-profile paths, access tokens, private keys, and files over 100 MB. Keep local paths and credentials out of every file.

## Bytes are part of the record

- `.gitattributes` sets `* -text`, so Git stores files exactly as written. Files use CRLF or LF. Keep each file's existing line endings and encoding.
- Do not run formatters, linters with autofix, or import sorters over inherited code. The dense style in `engine/` is inherited, and its sources are pinned by hash.
- Do not make cosmetic edits to files you are not otherwise changing. Every changed byte needs a manifest update and a reason.

## Model code

- The dated directories under `engine/data/` are import dependencies, not an archive. Modules load each other through `sys.path` insertion and path-based imports with short names. Do not rename, move, merge, or delete these directories or files, and do not convert them into a package.
- The engine checks its own sources: `transport.verify_legacy_sources()` compares AST hashes in `engine/data/2026-11-29-branched-transport-v25/legacy_sources.json`, and the configuration records the host file hash. An engine change needs a new reviewed record in `rest/engine_changes.json` (and, for the host, `rest/host_extension.json`), with evidence that earlier results are unchanged. Never update a pin to silence the guard.
- State order and the checkpoint schema are fixed. Address states by unique names (`rest_model.column_index`); the schema repeats some biological names, so a name that occurs more than once is rejected. Append new states at the end and never reorder or remove existing ones.
- The REST-FIX-005 configuration has 4,727 states. A different count means you changed the model.
- Never change an existing parameter value or default. A new mechanism or value must be an explicit build setting or rule that leaves earlier runs bit-for-bit unchanged when it is not used.
- Never edit a checkpoint or its fingerprints so that it will be accepted. Move a checkpoint between builds only with `Engine.port` / `port_checkpoint`, which accept only differences explained by the changed settings.
- Do not turn an unmeasured quantity into zero, and do not remove a mechanism because human data are missing.
- Fix numerical defects separately from scientific changes, in separate commits.

## Scientific claims

- The model is not calibrated to human motor neurons. Never claim otherwise.
- C08 is a candidate from a parameter search. Do not call it a default, healthy, validated, or accepted parameter set.
- The simulations cannot establish what causes ALS or predict whether a treatment works. Do not write text that implies either.
- Keep four things distinct in code comments, documentation, and reports: published measurements, values transferred from other cell types, numerical results, and hypotheses.
- Scenario grids and search bounds are not measured intervals or confidence intervals. Do not relabel them. The Kv7 conductances of Experiment 02, the production factors of Experiments 02 and 03 and the leak factors of Experiment 04 are scenario values.
- Report negative results and limitations next to positive ones.
- Record every new value with units, source DOI or URL, species and cell type, whether it is measured or assumed, and the test that could falsify it.
- Never infer a unit from a number. Schedules use seconds, voltage mV, current pA, conductance nS, and concentrations mostly micromolar, but some historical routines use milliseconds or normalised states.
- Never invent a citation, a measurement, or a result you did not run.

## Documentation and provenance

- All content is English.
- Files in `provenance/` and dated records in `rest/` and `results/` are historical records. Add a new record for new work; do not rewrite an old one to match the present.
- Do not hand-edit `parameters/registry.csv` or `parameters/registry.json`. They are generated exports and must stay consistent with each other. Their paths `data/<component>/…` refer to `engine/data/<component>/…`.
- When behaviour changes, update the documents that describe it: the root README, `docs/RUNNING.md`, `rest/README.md`, the experiment index, and the changelog. Changes made after a tagged release go under the "Unreleased" heading in `CHANGELOG.md`.
- Start commit subjects with `[claude]` or `[codex]` so the history records which agent made the change.

## Privacy and licensing

- Never add patient records, correspondence, contact details, email addresses, or downloaded copies of journal articles.
- Do not change `LICENSE.txt`, the preserved AGPL text, or third-party notices unless the owner asks. Do not invent prices or commercial terms.
- The owner removed the licensors' personal names from the current files on purpose. Do not add them back to any file, and do not restore them in older records.
- Do not import code whose licence conflicts with the Motoneuron Noncommercial Research License. Code adapted from Blue Brain Project/EPFL must keep its Apache-2.0 licence and notice files next to it (in `engine/data/`).
- Keep generated trajectories, caches, and virtual environments out of Git. `outputs/` is ignored for this reason.

Further background: [contributing](CONTRIBUTING.md), [scope](docs/SCOPE.md), [assumptions](docs/ASSUMPTIONS.md), [validation](docs/VALIDATION.md).
