# Motoneuron

**Investigating motor-neuron dysfunction and testing possible mechanisms of correction.**

Motoneuron is a mechanistic computational model in Python developed in the context of amyotrophic lateral sclerosis (ALS) research. It connects electrical activity with ion handling, energy supply, and selected processes of RNA and protein maintenance.

Our goal is to investigate how a defined molecular disturbance—such as reduced protein function, altered RNA processing, or limited resource supply—can disrupt cellular function, and which interventions could restore function or compensate for the disturbance. A further goal is to connect these model-based interventions to experimental compound databases and prioritize molecules for laboratory testing.

**Status:** research prototype. Release **0.9.0** adds the executable REST-FIX-005 resting-state experiment, prepared checkpoints and complete preparation protocol. The 0.8.0 R3.2 + S1 engine and earlier 0.7.0 scenarios remain available separately. Whole-model calibration against matched human motor-neuron data remains open. Automated compound selection is a planned capability, not a feature of this release.

[Model and equations](docs/MODEL.md) · [Runnable experiments](experiments/README.md) · [Experimental data requests](DATA_REQUESTS.md)

## Resting-state milestone — December 2026

**Resting-state criteria have now passed in the REST-FIX-005 working configuration.** The original 867 physical-state checks passed at model hour 1352; the last two glucose pools passed by hour **1520**, including three consecutive daily windows and the combined 72-hour window. Mitochondrial capacity ended near **98.4%** of its model reference in all three compartments.

![Resting-state checks, capacity and glucose trends in REST-FIX-005](results/rest-plateau/rest_plateau.png)

The top panel counts failures among the original 867 states; the middle shows mitochondrial capacity at daily endpoints; the bottom shows the two glucose trends that limited final acceptance. The trend limit is **±0.1% per day**, the range limit **1%**, and the capacity minimum **95%**. These are project criteria. Dotted lines mark 1352 and 1520 model hours. Slow drift within the limits remains; this is a defined numerical plateau, not an exact equilibrium or a measured healthy-human curve.

![Recovery after a small oxidative perturbation of the resting plateau](results/rest-plateau/rest_recovery.png)

From the same resting state, a one-hour oxidant-input change of **±5%** was compared with continued unperturbed rest. The figure shows the remaining capacity difference from the matched control as a percentage of its peak. Points are saved assessments, with lines joining them; the shaded band is at least 90% recovery. The complete criteria were confirmed for both signs at **26 model days** after removal (dotted line). This result is specific to that perturbation; other loads need separate checks.

**Version scope:** these results come from the later **REST-FIX-005** research configuration: Yellen energy settings, Fornasiero turnover, somatic amino-acid exchange **600 s**, amino-acid recovery yield **0.900**. Release **0.9.0** includes the frozen executable, checkpoints at **1448 h and 1520 h**, commands to recalculate rest and matched oxidative perturbations, and the full preparation history from hour 0. [Run the experiment](rest/README.md) · [Results and figures](results/rest-plateau/README.md) · [Release checks and limitations](docs/RELEASE_0.9.0.md).

<details>
<summary>Earlier load and fuel results — historical R3 configuration</summary>

### Load, recovery and fuel availability — historical R3 results

![Load and recovery in R3 with transport v2.5](results/six-topic/load_recovery.png)

**Load and recovery.** Six one-hour AMPA loads are compared with one six-hour load from the same 300 s prepared state (R3, transport v2.5; Burley/Ziller WT20_2 K4 conditional geometry). Soma ATP falls during pulses and partly recovers between them. Soma mitochondrial capacity declines under both schedules to about **73% of its reference after 72 h**. The 95% minimum and 98% endpoint are **project criteria**, not measured healthy-human curves, and both criteria are missed. [Repeated-load samples](results/six-topic/load72.csv) · [Continuous-load samples](results/six-topic/continuous72.csv).

![Mobile ATP, ADP and AMP under full and limited fuel supply](results/six-topic/fuel_adenylates.png)

**Fuel availability.** At 21 h 1 min, ATP accounts for **95.28%** of the mobile adenylate pool under full supply; with carbon supply ×0.25 and hexokinase activity ×0.5, **99.56% is AMP**. Each arm has its own 300 s preparation. Total ATP+ADP+AMP is conserved while usable ATP becomes scarce. Full supply is a **control mode of the same R3 model**, not an experimental healthy neuron. [Full-supply samples](results/six-topic/adenylates_full.csv) · [Limited-supply samples](results/six-topic/adenylates_limited.csv).

These figures use signed **R3** histories. The combined **R3.2 + S1** revision has separate short-run acceptance; the long curves must not be attributed to it. A measured healthy human motor-neuron trajectory for these protocols is not yet available. [Release evidence and limits](docs/RELEASE_0.8.0.md) · [28 deferred research tasks](docs/DEFERRED_0.8.0.md).

</details>

## Research workflow

Our goal is to investigate how a defined disturbance develops into motor-neuron dysfunction, then test which changes to the represented mechanisms might prevent, compensate for, or reverse that dysfunction.

1. **Define a disturbance:** reduce a represented protein activity, change its production or removal, disrupt transport, or limit a resource.
2. **Track the consequences:** compare with a matched model control to identify the sequence of changes, resource limitations, and feedback between processes.
3. **Test a proposed correction:** restore the affected function or modify an implemented compensatory mechanism, then assess recovery across several readouts.
4. **Connect the mechanism to candidate molecules:** use experimental compound data to identify relevant targets and directions of action.
5. **Evaluate candidates and prioritize experiments:** translate supported concentration–effect relationships into model perturbations, examine uncertainty, and select hypotheses for laboratory testing.

The current model supports constructing perturbation and correction experiments for selected implemented mechanisms. Each experiment still needs an explicit protocol, compatible configuration, matched control, and numerical checks; a general protein-knockout or rescue interface is not provided. Connecting compound databases to model parameters and automating candidate evaluation remain development goals.

## Model architecture

**The electrical core is a compartmental model using Hodgkin–Huxley-type equations.** It couples membrane activity to ion handling, energy supply, and selected molecular processes. Some electrical parameters are constrained by published iPSC motor-neuron recordings; this does not establish calibration of the complete model.

The current six-topic configuration adds transport of selected chemical pools across four regions of the neuronal process. This spatial transport layer is distinct from the electrical compartment model: local channel distributions and organelle chemistry are not yet fully resolved throughout the process.

| Layer | Represented processes |
| --- | --- |
| Electrical activity and ions | Membrane voltage, selected channel currents, sodium/potassium/chloride pools, calcium handling, and ion transport |
| Spatial transport | Exchange and donor-dependent reactions of selected ion and adenylate pools across four process regions, with amount accounting |
| Energy and redox metabolism | ATP/ADP/AMP, creatine/phosphocreatine, carbon-dependent energy supply, and the configured redox and resource reactions |
| Mitochondrial maintenance | Resource-dependent mitochondrial renewal and capacity, with separate controls for the mitochondrial branch and additional nucleotide-regeneration activity |
| Nuclear transport | Transport through the nuclear pore, the Ran cycle, transport carriers, and an optional competing cargo |
| TDP-43, RNA and protein maintenance | Selected TDP-43-dependent RNA-processing relationships, including STMN2 and KCNQ2 branches; RNA/protein production and turnover, ribosome processes, and local translation |
| Lysosomal and endolysosomal processes | A lysosomal chemical core and an endolysosomal population/cargo module with optional early aggregate coupling |

Implemented connections share resources and track material flows: pumps consume ATP, translation uses amino acids and energy, and changes in functional channel availability can affect electrical responses. Some connections remain incomplete. For example, endolysosomal population number and volume do not yet determine lysosomal pump activity and pH in the coupled model. Geometry, reaction detail, and enabled branches depend on the chosen configuration.

Earlier antioxidant scenarios remain available separately. Measurements, transferred values, effective relationships, and scenario assumptions are documented with their respective limitations in the model and release notes.

## Perturbations and possible correction

A model experiment changes an explicitly represented mechanism. Examples include reducing a supported protein activity, altering synthesis or turnover, limiting fuel supply, or changing nuclear transport. The model can then show how its represented states respond under those assumptions. It cannot simulate the removal of an arbitrary protein whose functions and interactions have not been included.

We distinguish **loss of function**, **loss of production**, and **increased removal**. Inactivating a protein differs from stopping its synthesis while the existing pool continues to turn over. A proposed intervention must preserve the intended coupling and material accounting.

Correction is evaluated against a matched model control through several outcomes: electrical responses, ion recovery, energy availability, molecular maintenance, and stability over the specified interval. Improvement in one outcome is insufficient to claim overall recovery. The control is not automatically a healthy human reference, and a simulated correction remains a hypothesis requiring experimental testing.

For future compound screening, each compound-to-model link will need experimental support for its target, direction of action, concentration–effect relationship, assay context, and uncertainty. Binding affinity alone is insufficient to specify a cellular response. The intended result is a set of mechanistically justified candidates for experimental evaluation.

## Current and retained configurations

| Configuration | Scope |
| --- | --- |
| **0.9.0: REST-FIX-005** | 4,727-state resting configuration; AA exchange 600 s and recovery yield 0.900; prepared checkpoints and rest/pulse/preparation scenarios. Use [run_rest.py](rest/README.md). |
| Retained 0.8.0: R3.2 + S1 | 4,727 states; spatial transport, energy and mitochondrial modules, nuclear transport, and lysosomal/endolysosomal coupling. Use `run_model.py`. |
| Retained from 0.7.0: C08 / Burley | 4,425 states; earlier reference configuration for integration, checkpoint continuation, and current-clamp experiments. Use `run_demo.py`. |
| Retained from 0.7.0: C08 / Burley with redox supply | 4,503 states; earlier opt-in antioxidant/resource configuration, including amino-acid, GSH and NADPH supply. Use the documented redox options of `run_demo.py`. |

These earlier configurations remain in the current repository; they are distinct scenarios, not interchangeable settings of the new interface. C08 is a parameter-search candidate. State counts include bookkeeping counters and do not measure biological completeness.

The historical 72-hour load and fuel figures above belong to **R3 with transport v2.5**. The combined **R3.2 + S1** revision has its own short-run acceptance and clean-install checks, including a 120-second comparison. The historical long curves do not establish long-run validation of the combined revision. Whole-model human calibration remains open.

See the [REST-FIX-005 instructions](rest/README.md) and [0.9.0 release notes](docs/RELEASE_0.9.0.md). For the retained 0.8.0 engine, see the [run instructions](https://github.com/osmirnoff02-cloud/motoneuron/blob/v0.8.0/docs/SIX_TOPIC_RUNNING.md), [release evidence and limitations](https://github.com/osmirnoff02-cloud/motoneuron/blob/v0.8.0/docs/RELEASE_0.8.0.md), and [model catalog](https://github.com/osmirnoff02-cloud/motoneuron/blob/v0.8.0/models/README.md).

## Quick start

Use Python **3.12** and the pinned dependencies. Simulations run locally; the export validation was performed on Windows.

Clone the repository:

```bash
git clone https://github.com/osmirnoff02-cloud/motoneuron.git
cd motoneuron
```

Create and activate an environment on Linux/macOS:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
```

Or on Windows PowerShell:

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\Activate.ps1
```

From the repository root, install the dependencies and check the REST-FIX-005 checkpoint:

```bash
python -m pip install -r requirements-lock.txt
python -I -B -X utf8 verify_package.py
python -B run_rest.py smoke --case control --smoke-seconds 120 --output outputs/rest-smoke
```

This advances the full 4,727-state model for 120 s from the supplied 1520 h checkpoint, then checks a further 120 s restart, with genuine Numba JIT. Compilation may take several minutes. Use a new output directory for every run. [Full 72 h rest, signed oxidative perturbations and complete preparation commands](rest/README.md). The retained 0.8.0 engine has [separate instructions](docs/SIX_TOPIC_RUNNING.md).

## Run an experiment

**Experiment 01: [Early calcium, calpain and TDP-43 response](experiments/calcium-tdp-early-response/README.md).** A four-arm, two-minute perturbation study with matched controls, tighter-tolerance repeats, scripts, model time series and three figures.

The retained 0.7.0 [experiment index](experiments/README.md) supplies complete commands, initial conditions, expected results, and reproduction status for:

- the default smoke and checkpoint-restart check;
- a Burley 25 pA current step;
- the 4,503-state redox smoke and restart check.

It also distinguishes runnable long protocols from historical studies that require checkpoints outside the public checkout. Dated scripts under `data` are not all standalone applications; use `run_rest.py` for REST-FIX-005, `run_model.py` for 0.8.0 and `run_demo.py` for the retained legacy scenarios.

The 0.8.0 interface saves the full state trajectory, initial right-hand side, schema, checkpoint, numerical summary, compiled-kernel signatures and execution hashes. The legacy `run_demo.py` also produces figures and selected time series; its `--full-trace` option is specific to that entry point. Report the version or commit, configuration, initial state, intervention, and solver settings when comparing results.

Long AMPA protocols use average receptor-opening schedules. Separate electrical probes after a load do not mean that every action potential was simulated continuously throughout the preceding hours or days.

[Extended protocols and outputs](docs/RUNNING.md) · [Validation record](docs/VALIDATION.md) · [Bundled results](results/README.md)

## Evidence and limitations

- **Implementation, numerical verification, and experimental validation are distinct.** Historical spike-count targets are regression references, not new independent human measurements.
- **Human calibration is incomplete.** Parameters combine measurements, fits, transfers from other systems, and explicit assumptions. Not all protein functions, metabolic pathways, cell interactions, or neuromuscular functions are represented.
- **Rest has passed for a defined working configuration.** REST-FIX-005 meets the reported finite-window criteria and recovers from the specified small oxidative perturbation. This does not establish an exact equilibrium, a calibrated healthy human reference, or stability under every load. Earlier redox configurations retain their documented GSH drift; use matched controls and the correct version.
- **Conclusions depend on the represented mechanisms and parameter uncertainty.** An absent effect in the model does not establish that a protein is biologically unimportant.
- **The model supports hypothesis testing.** It does not yet establish the cause of ALS in an individual or predict the clinical efficacy or safety of an intervention.

[Model assumptions](docs/ASSUMPTIONS.md) · [Redox scenario and limitations](docs/REDOX_STAGE_0.7.0.md)

## Contribute or cite

We welcome independent reproduction, checks of equations and units, alternative mechanisms, and experimental data that can constrain unresolved assumptions. Null results and contradictory evidence are useful.

[DATA_REQUESTS.md](DATA_REQUESTS.md) describes 43 groups of open questions. Particularly useful contributions include matched human iPSC-MN measurements of electrical responses, ions, energy pools, protein abundance/localization, RNA processing, and changes after perturbation and recovery. Include units, cell maturity, recording conditions, calibration, replicates, uncertainty, and reuse terms. A link to an existing dataset is enough to start.

When citing Motoneuron, identify the version and, where relevant, the commit and configuration. See [citation metadata](CITATION.cff), [contribution guidance](CONTRIBUTING.md), and [issue templates](.github/ISSUE_TEMPLATE/README.md).

## Explore the repository

| Path | Contents |
| --- | --- |
| [models](models) | Supported configurations, parameter sources, and evaluations |
| [experiments](experiments) | Protocols, commands, reference checks, and reproduction status |
| [run_rest.py](run_rest.py) | REST-FIX-005 rest, perturbation and complete preparation entry point |
| [rest/README.md](rest/README.md) | Checkpoints, configuration, commands, criteria and expected runtime |
| [run_model.py](run_model.py) | Retained six-topic 0.8.0 simulation entry point |
| [motoneuron](motoneuron) / [runtime/data](runtime/data) | Public interface and signed six-topic runtime inputs |
| [run_demo.py](run_demo.py) | Retained 0.7.0 simulation entry point |
| [data/neuron-model](data/neuron-model) | Integrated interface and state layout |
| [data](data) | Dated components and source-linked inputs |
| [parameters](parameters) | Parameter inventories, ranges, and scenario settings |
| [docs](docs) | Model documentation, assumptions, and validation |
| [provenance](provenance) | Source records, checksums, and release verification |
| [CHANGELOG.md](CHANGELOG.md) | Release history |

## Mission

The project aims to keep published model versions accessible for research into ALS and related neurological diseases, and to support collaboration on prevention and treatment research. [Original mission statement](provenance/MISSION.md).

## License

The **Motoneuron Noncommercial Research License 1.0** permits noncommercial scientific research. Commercial use of material offered only under these terms requires a separate written agreement. Version 0.1.2 remains available under AGPL-3.0-only, and separately licensed third-party material retains its terms.

[License](LICENSE.txt) · [Commercial enquiries](COMMERCIAL_LICENSE.md) · [License scope](docs/LICENSE_SCOPE.md) · [Third-party notices](THIRD_PARTY_NOTICES.md)
