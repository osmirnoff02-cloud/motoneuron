# Unreleased

- Publish the [UNC13A splice-correction study](experiments/unc13a-splice-correction/README.md) for MN01.3 with compact observations, analysis code, figures and a web page. Model files, release results and tags are unchanged.
- Run the 10 ms MN01.3 check in the GitHub workflow on Linux, Windows and macOS.
- Update the [validation record](docs/VALIDATION.md), [scope](docs/SCOPE.md) and [model description](docs/MODEL.md) for MN01.3. Model code, parameters and references are unchanged.

# 0.12.0 — 2026-12-25

- Add the [MN01.3 model and short run](docs/RELEASE_0.12.0.md). Compare native and −81 mV chloride settings, examine STMN2 transit and UNC13A priming, and track GCN2 sensing of accessible tRNA and stalled ribosomes.
- Record 72-hour rest in ten profiles, 40 stimulus checks and 28-day recovery in 30 branches. Expose the archived decisions with `run_mn013.py report`.
- Keep the REST-FIX-005 experiment interface, checkpoints and references unchanged. The new runner uses a separate source tree.
- Add the release summary and return table to the website. Include the [chloride studies](https://motoneuron.ai/research/chloride/).

- Publish the preliminary [STMN2 delivery study](experiments/stmn2-delivery/README.md) with analysis code, compact inputs, figures and a web explorer. Model files and release experiments are unchanged.

- Add the [Motoneuron research website](website/README.md), with an introduction to the model, experiment links, and contribution resources.
- Website: blend the hero illustration into the page, label experiment cards with their numbers, keep the model introduction in view beside its details, make keyboard focus visible on buttons, and add link-preview metadata.
- Deploy the website to Cloudflare Pages from GitHub Actions when its files change on `main`.
- Add a research overview, labeled model diagram, and Experiment 03 chart to the website homepage.
- Add a research library with archived figures, source data, experiment protocols, and selected papers and preprints.
- Website: below the unchanged hero, present Experiments 02–04 as a research synopsis with numbered sections, tables of the published results, an interactive chart of the hourly courses, the measurements that would change the results, reproduction commands and references.
- Website: add the Axon mark to the wordmark and browser tab.
- Website: open external links in a new tab.
- Website: add a section on therapeutic research that maps the published results to questions drug-discovery programmes face, states what the model can and cannot do for them, and explains research and commercial licensing; add it to the navigation.

# 0.11.0 — 2026-12-10

Added optional seeded recruitment of full-length cytoplasmic TDP-43, a separate cumulative ledger and a short paired restart check. Existing protocols leave capture off. [Usage and limits](docs/RELEASE_0.11.0.md).

# 0.10.1 — 2026-12-09

The engine now builds on computers whose processor or BLAS/numpy kernels differ from the reference machine; README section on the experiments. [Release notes, checks and limits](docs/RELEASE_0.10.1.md).

- Fix: the GitHub workflow of 0.10.0 failed on Linux, Windows and macOS at `run_rest.py inspect` with `REST-FIX-003 changed the solved block reference: k_damage_s`. The build solves the mitochondrial renewal reference numerically, and its last digits depend on the CPU and BLAS/numpy kernels. The check in `engine/data/2026-12-01-rest-equilibrium/run_rest_fix.py` required exact equality with the sealed values; it now compares within 1e-9 relative. `rest_model.port_checkpoint` likewise accepts such differences in the configuration and baseline state of the release checkpoints: numbers within 1e-9 relative, solver residuals below 1e-9, and the baseline digests then follow the build. On the reference machine nothing changes and results are identical bit for bit to 0.10.0. The same check was present, unchanged, in the `rest_runtime/` of 0.9.0, whose workflow did not build it.
- `run_rest.py` writes `port_record.json` with the deviations found when a release checkpoint is moved to the build; `prepare` compares the fresh initial state within 1e-9 and reports the deviation.
- README: the experiments section follows the research workflow and gives, for Experiments 02–04, what is changed and the main result, with links.

# 0.10.0 — 2026-12-09

One engine, an explicit experiment interface and Experiments 02–04. [Release notes, checks and limits](docs/RELEASE_0.10.0.md).

- `engine/` is the REST-FIX-005 runtime of 0.9.0 (`rest_runtime/`) with five explicit edits in its host file that add four keyword arguments (`solver_extension`, `derivative_adjustment`, `kcnq_current_off`, `nuclear_transport_adjustment`); without them it runs as in 0.9.0. The host source pin and two configuration entries that record the host file hash are updated as reviewed changes in `rest/engine_changes.json`.
- New experiment interface `rest_model.py`; `run_rest.py` rewritten on it without run-time substitution of engine functions, solver interception or reading caller frames. The 600 s amino-acid exchange is a build setting instead of a positional overwrite after construction; states are addressed by unique names. Right-hand sides, the one-hour pulse and the 72 h rest are identical bit for bit to 0.9.0.
- Add Experiment 02 (reduced TDP-43 production, KCNQ2 mis-splicing and the firing threshold) with its driver and start state, the rest point of the release build at 2528 h. Its reference runs were recalculated from that start state; compact reference, results, figures and a reproduction record are in the experiment folder.
- Add Experiment 03 (STMN2 under reduced TDP-43 production, and its return) and Experiment 04 (TDP-43 leaves the nucleus through the pore), with drivers on the new interface, compact references, results, figures and reproduction records. Experiment 04 uses the new keyword `nuclear_transport_adjustment`, which changes the parameter vector of the nuclear-transport block in the call that computes that block only.
- Add `tests/check_smoke.py`; the workflow runs the package check and the one-hour pulse on Linux, Windows and macOS.
- Remove the 0.8.0 six-topic engine (`runtime/`, `data/`, `run_model.py`, `run_demo.py`), code and records that run only through it (`motoneuron/`, `models/`, the 0.7.0/0.8.0 protocols, Experiment 01, their tests, the optional NEURON replay) and the results, stage notes and provenance of stages 0.3–0.8. They remain at the v0.9.0 tag.
- Move the Apache-2.0 license and notice files of the code adapted from Blue Brain Project/EPFL next to that code in `engine/data/`; the third-party notices point there.

# 0.9.0 — 2026-12-06

Executable REST-FIX-005 resting-state experiment: frozen engine, checkpoints at 1448 h and 1520 h, rest, oxidant-pulse recovery and complete preparation protocols. [Release notes](docs/RELEASE_0.9.0.md). The entries below were listed as unreleased before the tag.

- Publish the REST-FIX-005 resting-state milestone, numerical evidence and two reproducible figures; update README rest status while preserving historical R3/v0.8.0 limits. This is a result publication, not a new executable model release.

- Add Experiment 01: a reproducible four-arm calcium/calpain/TDP-43 study on the signed 0.8.0 runtime, including eight model time series, numerical limits and three figures. Model equations and the v0.8.0 tag are unchanged.

- Clarify the README research workflow, the 0.8.0 model architecture, perturbation limits, and current versus retained configurations. Model code, parameters, and numerical evidence are unchanged.

# 0.8.0 — 2026-11-30

Six-topic R3.2 + S1 package; conservative ring adenylates, energy/mitochondria, NCT and lysosomal integration. [Evidence, negative results and scope](https://github.com/osmirnoff02-cloud/motoneuron/blob/v0.9.0/docs/RELEASE_0.8.0.md).

## Earlier main-branch updates included in 0.8.0

These earlier changes are included in 0.8.0 and were not part of the v0.7.0 tag. They did not change the retained legacy model equations, parameter values or numerical references.

- Licence notice: the copyright line naming individuals was removed from `LICENSE.txt` and the Licensors are now defined without names. The terms are otherwise unchanged and earlier releases keep their published text. [Record](provenance/license_notice_2026-11-15.json)
- The repository is English-only. Parameter registry labels were translated; no numeric value changed.
- Added [experiment records](experiments/README.md), a [model catalog](https://github.com/osmirnoff02-cloud/motoneuron/blob/v0.9.0/models/README.md), a redox smoke reference and a verification workflow that runs both smoke experiments on Linux, macOS and Windows.
- `run_demo.py` accepts only declared candidate names such as `C08`; forms such as `C8` or `C-1` are rejected before an output directory is created. `summary.json` gains `checkpoint_used` and the restart tolerances that were applied.
- `tests/check_output.py` takes `--experiment ID`, compares the initial baseline within a tolerance instead of bitwise, and requires the restart tolerances used by a run to equal the experiment record.
- Experiment records and model manifests name the runtime state-schema hash `state_schema_sha256` (previously `state_layout_sha256`); it is not the hash of `state_layout_v1.json`. `tests/check_catalog.py` checks that the catalog and the records agree.
- The mission statement and publication checklist moved to `provenance/`.

# 0.7.0 — 2026-11-15

Opt-in 4503-state branch: GAP43/ribosomal budgets, lipid and peroxide blocks, shared antioxidant budget, finite amino-acid/GSH recycling and explicit NADPH supply; new `--redox-v15` run option. Out-of-turn snapshot; open items and limits are listed in the [details](https://github.com/osmirnoff02-cloud/motoneuron/blob/v0.9.0/docs/REDOX_STAGE_0.7.0.md). Earlier scenarios, license terms and prior AGPL rights unchanged.

# 0.6.0 — phase-aware recovery

Added full stimulus-offset comparisons, corrected actual-last-spike recovery, and expanded kinetic search with full acceptance. [Details](https://github.com/osmirnoff02-cloud/motoneuron/blob/v0.9.0/docs/PHASE_STAGE_0.6.0.md).

# 0.5.0 - 2026-11-14

Optional effective-gate waveform refinement, preserved historical counts and paired long potassium recovery. [Validation and limits](https://github.com/osmirnoff02-cloud/motoneuron/blob/v0.9.0/docs/WAVEFORM_STAGE_0.5.0.md). The 0.4.0 data-request work below is retained.

# 0.4.0 — 2026-11-14

- Add DATA_REQUESTS.md beside README, with 43 English experimental-data requests and a sanitized 1,044-record numeric catalogue. Link it from both GitHub's displayed README and the root README.
- Remove _codex and _claude suffixes from public filenames; update imports, commands and references. Entry point is now run_demo.py; generated output filenames also omit suffixes. Original paths and hashes remain in provenance. This is a filename/interface migration, not a change to model equations or parameter values.
- Retain the optional acid-removal scenario from 0.3.0. Human calibration remains open.
- Correct inherited homepage wording to retain the 0.2.0 license boundary; license terms and prior AGPL rights are unchanged.
- Validation details are recorded in docs/DATA_REQUESTS_RELEASE.md.

# 0.3.0 — 2026-11-14

Optional PMCA proton/Na-H exchange closure, full-state restart, historical electrical panel and long conditional recovery results. [Details](https://github.com/osmirnoff02-cloud/motoneuron/blob/v0.9.0/docs/ACID_STAGE_0.3.0.md). Existing license and earlier AGPL rights preserved; no human calibration claim.

# 0.2.0 — 2026-11-14

- Adopted Motoneuron Noncommercial Research License 1.0 for releases carrying these terms: noncommercial scientific research is free; commercial use requires a separate agreement.
- Preserved 0.1.2 and previously granted AGPL rights. Unchanged code remains available from that release under AGPL, including compliant commercial use.
- Updated bilingual guidance, mission interpretation, contribution policy and citation license URL; no model code or numerical input changes.
- Restored the Apache-2.0 license and attribution notice referenced by the Blue Brain/EPFL CK adaptation but missing from the earlier package.
- Numerical tests were not rerun for this documentation/notice-only change. Package hashes, links, citation fields and retained executable bytes were checked.


# 0.1.2 — 2026-11-14

- Prepared the owner-authorized public snapshot for `osmirnoff02-cloud/motoneuron`.
- Added repository and download instructions, project-level citation and current publication guidance.
- Retained the tested executable snapshot, inputs, numerical references and AGPL-3.0-only license unchanged.
- Regenerated integrity hashes and a separate ZIP; earlier archives retained.


# 0.1.1-prepublication — 2026-11-14

- Applied owner-selected GNU AGPL version 3 only, using the unchanged official license text.
- Added the owner-approved mission; it is not an additional license condition.
- Updated citation metadata, contribution/release instructions and licensing scope; personal attribution remains provisional.
- Model source, inputs, parameters and numerical references are byte-identical to 0.1.0-prepublication. Numerical tests were not rerun for this documentation/license-only update.
- Regenerated package hashes and verified the new ZIP. The previous ZIP is retained; no publication or deletion.


# 0.1.0-prepublication — 2026-11-13

- Owner-selected project title: Motoneuron.
- Selected full integrated-model dependency closure and small runtime data exported with SHA-256 provenance.
- Added a portable read-only wrapper, short/full electrical examples, long-protocol commands and output checks.
- Deferred optional legacy NEURON initialization in two exported files; scientific equations and parameter values retained.
- Added project documentation, parameter inventory without correspondence fields, selected historical evidence and explicit limitations.
- Prepared an isolated-environment reproduction check. See docs/VALIDATION.md for the observed result and its limits.
- No publication, deletion of originals, transfer of private Git history or automatic license grant.
