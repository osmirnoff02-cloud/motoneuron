# Motoneuron

[Project website](https://motoneuron.ai/)

**Investigating motor-neuron dysfunction and testing possible mechanisms of correction.**

Motoneuron is a mechanistic computational model in Python developed in the context of amyotrophic lateral sclerosis (ALS) research. It connects electrical activity with ion handling, energy supply, and selected processes of RNA and protein maintenance.

Our goal is to investigate how a defined molecular disturbance—such as reduced protein function, altered RNA processing, or limited resource supply—can disrupt cellular function, and which interventions could restore function or compensate for the disturbance. A further goal is to connect these model-based interventions to experimental compound databases and prioritize molecules for laboratory testing.

[**What we want to test**](docs/RESEARCH_QUESTIONS.md) · Can correcting RNA splicing restore firing and repeated neurotransmitter release? Can a brief calcium load disrupt nuclear transport for a day?

**Motoneuron 0.12.0 · Research prototype** · [Download ZIP](https://github.com/osmirnoff02-cloud/motoneuron/releases/download/v0.12.0/motoneuron-0.12.0.zip) · [Quick start](#quick-start) · [Release notes](docs/RELEASE_0.12.0.md)

## What’s new in 0.12.0

The new **MN01.3** model connects electrical activity, molecular transport and the stress response. You can run a short simulation locally or inspect the results of four weeks of simulated recovery without rerunning the study.

- **Compare electrical conditions.** Start with the model’s native chloride setting or a chloride reversal potential of −81 mV. Compare the response to the same 20 pA current and inspect voltage and ion concentrations together.
- **Follow proteins between compartments.** Track STMN2 in four stages of transit toward the axon. Additional outputs cover calpain-sensitive nuclear pore proteins and UNC13A-dependent vesicle priming.
- **Examine translation stress.** The GCN2 sensor now distinguishes the fraction of uncharged tRNA it can access from the total pool. Stalled ribosomes and energy availability also enter the response. The accessible fraction of 4% is a scenario assumption.
- **Check recovery against a concurrent control.** Each of ten profiles passed 72 model hours of rest. All 40 stimulus checks passed. For each profile, the model then followed an untreated control and two one-hour changes in oxidant input for 28 days after withdrawal.

| Profiles meeting the direct return criterion | Day 3 | Day 7 | Day 28 |
| --- | ---: | ---: | ---: |
| Oxidant input −5% | 10/10 | 0/10 | 10/10 |
| Oxidant input +5% | 0/10 | 10/10 | 10/10 |

**Both directions passed the full numerical checks at day 28.** The earlier results varied by day. These observations do not identify the first sustained return. [Criteria and interpretation](docs/RELEASE_0.12.0.md) · [Results for all 30 branches](results/mn013/checks.json)

Whole-model human calibration remains open. These simulations cannot predict treatment response. The broader research series is still running. The public MN01.3 example starts from fresh inputs. The long checks above are archived results from the research build.

## Reproducing earlier work

The REST-FIX-005 engine, [optional seeded TDP-43 capture](docs/RELEASE_0.11.0.md) and Experiments 02–04 keep their original commands and reference files. For records from stages 0.3–0.8 see the [v0.9.0 tag](https://github.com/osmirnoff02-cloud/motoneuron/tree/v0.9.0).

[Model and equations](docs/MODEL.md) · [Run the model](docs/RUNNING.md) · [Experiments](experiments/README.md) · [Experimental data requests](DATA_REQUESTS.md)

### Earlier resting state in REST-FIX-005

**Resting-state criteria have passed in the REST-FIX-005 configuration.** The original 867 physical-state checks passed at model hour 1352; the last two glucose pools passed by hour **1520**, including three consecutive daily windows and the combined 72-hour window. Mitochondrial capacity ended near **98.4%** of its model reference in all three compartments.

![Resting-state checks, capacity and glucose trends in REST-FIX-005](results/rest-plateau/rest_plateau.png)

The top panel counts failures among the original 867 states; the middle shows mitochondrial capacity at daily endpoints; the bottom shows the two glucose trends that limited final acceptance. The trend limit is **±0.1% per day**, the range limit **1%**, and the capacity minimum **95%**. These are project criteria. Dotted lines mark 1352 and 1520 model hours. Slow drift within the limits remains; this is a defined numerical plateau, not an exact equilibrium or a measured healthy-human curve.

![Recovery after a small oxidative perturbation of the resting plateau](results/rest-plateau/rest_recovery.png)

From the same resting state, a one-hour oxidant-input change of **±5%** was compared with continued unperturbed rest. The figure shows the remaining capacity difference from the matched control as a percentage of its peak. Points are saved assessments, with lines joining them; the shaded band is at least 90% recovery. The complete criteria were confirmed for both signs at **26 model days** after removal (dotted line). This result is specific to that perturbation; other loads need separate checks.

**Configuration:** Yellen energy settings, Fornasiero turnover, somatic amino-acid exchange **600 s**, amino-acid recovery yield **0.900**, 4,727 states. Checkpoints at **1448 h** and **1520 h** and the full preparation protocol from hour 0 are included. [Run the resting-state experiments](rest/README.md) · [Results and figures](results/rest-plateau/README.md).

## Research workflow

Our goal is to investigate how a defined disturbance develops into motor-neuron dysfunction, then test which changes to the represented mechanisms might prevent, compensate for, or reverse that dysfunction.

1. **Define a disturbance:** reduce a represented protein activity, change its production or removal, disrupt transport, or limit a resource.
2. **Track the consequences:** compare with a matched model control to identify the sequence of changes, resource limitations, and feedback between processes.
3. **Test a proposed correction:** restore the affected function or modify an implemented compensatory mechanism, then assess recovery across several readouts.
4. **Connect the mechanism to candidate molecules:** use experimental compound data to identify relevant targets and directions of action.
5. **Evaluate candidates and prioritize experiments:** translate supported concentration–effect relationships into model perturbations, examine uncertainty, and select hypotheses for laboratory testing.

The model supports perturbation and correction experiments for selected implemented mechanisms. `rest_model.py` provides the building blocks: build settings (amino-acid exchange, oxidant input, Kv7 conductance and gate, a constant somatic current), solver hooks, a rule on the derivative for production changes, checkpoint transfer between builds, and state access by unique column names. Each experiment still needs an explicit protocol, a matched control and numerical checks; a general protein-knockout or rescue interface is not provided.

## Experiments

[UNC13A splice correction after a deficit](experiments/unc13a-splice-correction/README.md) · [Explore the data](https://motoneuron.ai/research/unc13a/). This MN01.3 study follows RNA, protein and release when correction starts three days into a deficit. The model ties release linearly to terminal UNC13A, an assumption that is untested for human neurons.

[STMN2 delivery and recovery](experiments/stmn2-delivery/README.md) · [Explore the data](https://motoneuron.ai/research/stmn2/). This preliminary MN01.1 study uses a separate research build. The experiments below use the release engine.

Computational experiments on the role of TDP-43 in the model motor neuron. Each starts from the rest point of the release build (model hour 2528, supplied in the package), follows a changed branch and a matched control for up to four weeks of model time, and reports one time series for one parameter set: a scenario calculation, not a measurement or a calibration against human motor neurons. [Experiment index, entry points and checks](experiments/README.md).

| Experiment | What is changed | Main result |
| --- | --- | --- |
| [02: Reduced TDP-43 production, KCNQ2 mis-splicing and the firing threshold](experiments/tdp43-kcnq2-threshold/README.md) | TDP-43 production halved for four weeks; scenario Kv7 conductance 2 or 5 nS | Nuclear TDP-43 settled 17% below the control within about one week; KCNQ2 RNA without exon 5 rose from 1.0% to 6.9%; the firing threshold fell by only 1–2%, all of it through the Kv7 current |
| [03: STMN2 under reduced TDP-43 production, and its return](experiments/tdp43-stmn2-recovery/README.md) | Production ×0.5 and ×0.25 for four weeks; ×0.5 for one week, then full production | STMN2 fell about half as far as nuclear TDP-43 and reached its new level within about one week; after production returned, every reported quantity came back to the control within one to two weeks |
| [04: TDP-43 leaves the nucleus through the pore](experiments/tdp43-nuclear-leak/README.md) | Passive pore permeability for TDP-43 ×3 and ×10 for four weeks; production unchanged | Autoregulation raised TDP-43 synthesis: nuclear TDP-43 came back to −2% and −8% of the control, cytoplasmic TDP-43 rose ×1.26 and ×2.14, and STMN2 followed nuclear TDP-43 as in Experiment 03 |

Resting-state runs — the 72-hour rest window, a ±5% oxidant pulse with 28 days of recovery, and the complete 0–1520 h preparation — are described in [rest/README.md](rest/README.md). Experiment 01 (early calcium, calpain and TDP-43 response) ran on the 0.8.0 engine and remains at the [v0.9.0 tag](https://github.com/osmirnoff02-cloud/motoneuron/tree/v0.9.0/experiments/calcium-tdp-early-response).

## Model architecture

**The electrical core is a compartmental model using Hodgkin–Huxley-type equations.** It couples membrane activity to ion handling, energy supply, and selected molecular processes. Some electrical parameters are constrained by published iPSC motor-neuron recordings; this does not establish calibration of the complete model.

The configuration adds transport of selected chemical pools across four regions of the neuronal process. This spatial transport layer is distinct from the electrical compartment model: local channel distributions and organelle chemistry are not yet fully resolved throughout the process.

| Layer | Represented processes |
| --- | --- |
| Electrical activity and ions | Membrane voltage, selected channel currents, sodium/potassium/chloride pools, calcium handling, and ion transport |
| Spatial transport | Exchange and donor-dependent reactions of selected ion and adenylate pools across four process regions, with amount accounting |
| Energy and redox metabolism | ATP/ADP/AMP, creatine/phosphocreatine, carbon-dependent energy supply, and the configured redox and resource reactions |
| Mitochondrial maintenance | Resource-dependent mitochondrial renewal and capacity, with separate controls for the mitochondrial branch and additional nucleotide-regeneration activity |
| Nuclear transport | Transport through the nuclear pore, the Ran cycle, transport carriers, and an optional competing cargo |
| TDP-43, RNA and protein maintenance | Selected TDP-43-dependent RNA-processing relationships, including STMN2 and KCNQ2 branches; RNA/protein production and turnover, ribosome processes, and local translation |
| Lysosomal and endolysosomal processes | A lysosomal chemical core and an endolysosomal population/cargo module with optional early aggregate coupling |

Implemented connections share resources and track material flows: pumps consume ATP, translation uses amino acids and energy, and changes in functional channel availability can affect electrical responses. Some connections remain incomplete. For example, endolysosomal population number and volume do not yet determine lysosomal pump activity and pH in the coupled model.

## Perturbations and possible correction

A model experiment changes an explicitly represented mechanism. Examples include reducing a supported protein activity, altering synthesis or turnover, limiting fuel supply, or changing nuclear transport. The model can then show how its represented states respond under those assumptions. It cannot simulate the removal of an arbitrary protein whose functions and interactions have not been included.

We distinguish **loss of function**, **loss of production**, and **increased removal**. Inactivating a protein differs from stopping its synthesis while the existing pool continues to turn over. A proposed intervention must preserve the intended coupling and material accounting.

Correction is evaluated against a matched model control through several outcomes: electrical responses, ion recovery, energy availability, molecular maintenance, and stability over the specified interval. Improvement in one outcome is insufficient to claim overall recovery. The control is not automatically a healthy human reference, and a simulated correction remains a hypothesis requiring experimental testing.

## Quick start

Use Python **3.12** and the pinned dependencies. Simulations run locally.

```bash
git clone --branch v0.12.0 --depth 1 https://github.com/osmirnoff02-cloud/motoneuron.git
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

From the repository root, inspect the MN01.3 results with Python alone, then install the pinned dependencies to run the model.

```bash
python -I -B -X utf8 verify_package.py
python -I -B -X utf8 run_mn013.py report
python -m pip install -r requirements-lock.txt
python -I -B -X utf8 run_mn013.py run --output outputs/mn013
```

The 10 ms example checks the final 4,727 core values against a saved research run. Compilation can take several minutes. Open `summary.json` for the checks and column names. The time series are in `trace.npz`. [Compare backgrounds or apply current](docs/RUNNING.md#mn013).

To reproduce the older **REST-FIX-005** pulse check, use a separate process.

```bash
python -I -B -X utf8 run_rest.py smoke --smoke-seconds 3600 --output outputs/pulse-smoke
python -I -B -X utf8 tests/check_smoke.py outputs/pulse-smoke
```

The smoke run advances the full 4,727-state model from the supplied 1520 h checkpoint through a one-hour ±5% oxidant pulse and 120 s after its removal, in three branches, with genuine Numba JIT. Compilation and model construction take several minutes. `tests/check_smoke.py` compares the result with the release reference. Use a new output directory for every run. [All commands, runtimes and outputs](docs/RUNNING.md).

## Evidence and limitations

- **Implementation, numerical verification, and experimental validation are distinct.** The checks of this release establish numerical reproducibility, not biological validity.
- **Human calibration is incomplete.** Parameters combine measurements, fits, transfers from other systems, and explicit assumptions. Not all protein functions, metabolic pathways, cell interactions, or neuromuscular functions are represented.
- **Rest has passed for a defined working configuration.** REST-FIX-005 meets the reported finite-window criteria and recovers from the specified small oxidative perturbation. This does not establish an exact equilibrium, a calibrated healthy human reference, or stability under every load.
- **Conclusions depend on the represented mechanisms and parameter uncertainty.** An absent effect in the model does not establish that a protein is biologically unimportant.
- **The model supports hypothesis testing.** It does not yet establish the cause of ALS in an individual or predict the clinical efficacy or safety of an intervention.

[Model assumptions](docs/ASSUMPTIONS.md) · [Validation record](docs/VALIDATION.md)

## Contribute or cite

We welcome independent reproduction, checks of equations and units, alternative mechanisms, and experimental data that can constrain unresolved assumptions. Null results and contradictory evidence are useful.

[DATA_REQUESTS.md](DATA_REQUESTS.md) describes 43 groups of open questions. Particularly useful contributions include matched human iPSC-MN measurements of electrical responses, ions, energy pools, protein abundance/localization, RNA processing, and changes after perturbation and recovery. Include units, cell maturity, recording conditions, calibration, replicates, uncertainty, and reuse terms. A link to an existing dataset is enough to start.

When citing Motoneuron, identify the version and, where relevant, the commit and configuration. See [citation metadata](CITATION.cff), [contribution guidance](CONTRIBUTING.md), and [issue templates](.github/ISSUE_TEMPLATE/README.md).

## Explore the repository

| Path | Contents |
| --- | --- |
| [run_mn013.py](run_mn013.py) · [mn013](mn013) | Extended MN01.3 simulation and [long-run decisions](results/mn013/checks.json) |
| [run_rest.py](run_rest.py) | Resting-state experiments: inspect, smoke, rest, recovery, prepare |
| [rest_model.py](rest_model.py) | Experiment interface: build settings, solver hooks, checkpoint transfer, named states |
| [engine](engine) | The REST-FIX-005 engine: dated model components and inputs (the `rest_runtime` of 0.9.0 with explicit extension points) |
| [rest](rest) | Checkpoints, protocols, configuration, criteria and verification of the resting state |
| [experiments](experiments) | Experiments 02–04 and the experiment index |
| [results](results) | Resting-state results and figures |
| [tests](tests) | Numerical checks of outputs against release references |
| [tools/nct_analyzers](tools/nct_analyzers) | Readers for nuclear-transport analyses (no model import) |
| [parameters](parameters) | Parameter inventories, ranges, and scenario settings |
| [docs](docs) | Model documentation, assumptions, running guide and validation |
| [website](website/README.md) | Research website source and Cloudflare Pages deployment settings |
| [provenance](provenance) | Package manifest, source records and license history |
| [CHANGELOG.md](CHANGELOG.md) | Release history |

## Mission

The project aims to keep published model versions accessible for research into ALS and related neurological diseases, and to support collaboration on prevention and treatment research. [Original mission statement](provenance/MISSION.md).

## License

The **Motoneuron Noncommercial Research License 1.0** permits noncommercial scientific research. Commercial use of material offered only under these terms requires a separate written agreement. Version 0.1.2 remains available under AGPL-3.0-only, and separately licensed third-party material retains its terms.

[License](LICENSE.txt) · [Commercial enquiries](COMMERCIAL_LICENSE.md) · [License scope](docs/LICENSE_SCOPE.md) · [Third-party notices](THIRD_PARTY_NOTICES.md)
