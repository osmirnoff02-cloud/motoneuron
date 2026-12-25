# Motoneuron 0.12.0 — transport, stress and recovery in MN01.3

25 December 2026 · [Quick start](../README.md#quick-start) · [Run guide](RUNNING.md) · [Results by profile](../results/mn013/checks.json)

MN01.3 makes it possible to ask how a change in electrical conditions travels through the same model as protein delivery and the cell’s response to stress. The release includes the coupled equations, a short executable example, a reference vector from the research build and the decisions from its longer numerical checks. The previous REST-FIX-005 engine and its published experiments remain available under their original commands.

## What changed since 0.11.0

| Question | What the extended model represents | How to examine it |
| --- | --- | --- |
| How does chloride affect electrical activity? | KCC2 and NKCC1 transport chloride with other ions. The starting chloride reversal potential can follow the native initialization or start at −81 mV. Kv7 kinetics can include a slow component. | Compare the two starting backgrounds in the [runner](../run_mn013.py). The [profile definitions](../mn013/data/neuron-model/research_model.py) and [Kv7 equations](../mn013/data/neuron-model/kcnq2_kv7.py) specify the inputs. |
| Where can protein availability change? | STMN2 production and delivery are separate. Four transit stages represent delays and loss on the way to the axon. Calpain activity can change the modeled availability of nuclear pore proteins. A separate UNC13A branch follows vesicle priming. | Compare the main state with the additional columns in [research links](../mn013/data/neuron-model/research_links.py) and the [UNC13A module](../mn013/data/neuron-model/unc13a.py). These relative pools have their own units. |
| How does the model sense translation stress? | GCN2 responds to an accessible fraction of uncharged tRNA, stalled ribosomes and available energy. The charging reaction still sees the full pool. Mitochondrial feedback uses a baseline established from the host. | See the [sensor equations](../mn013/data/neuron-model/mn013_response.py) and [scenario assumptions](../parameters/mn013.json). The assumed 4% accessible fraction maps a nominal 25 µM pool to 1 µM. This fraction has not been measured in human motor neurons. |
| What changed in numerical accounting? | The ATP cost reference is derived from the untreated schedule so restarting during a perturbation no longer changes that reference. The recovery check distinguishes free process calcium from the rate of external calcium exchange. | See the [coupled host](../mn013/data/2026-10-28-takeuchi-balaji/adaptive_recycling_neuron.py) and [archived decisions](../results/mn013/checks.json). |

The extended profile enables several scenarios together. The AIS and myelin readouts project model voltages onto assumed geometry. They do not simulate propagation along an independently resolved axon. Protein delivery does not measure axon regrowth or muscle function.

## What passed in the research build

The tested MN01.3 BR17 build is `ea53ba1298ac6a4504dc46ca788176cecf85919a6b5e3fbd5a41b617a91380bb`. The ten profiles combine two chloride backgrounds with five model settings. These include the reference settings, two Kv7 kinetic variants and two ADAR2 mappings. Each profile used its own starting state. Each profile represents a computational scenario. The counts describe model settings and cannot be used to estimate population frequencies.

1. **Rest.** All ten profiles passed 72 continuous model hours, with three 24-hour windows and the pooled 72-hour interval. The record covers 630 blocks. The stability tests include trend and span limits of 0.1% per day and 1% respectively, plus capacity, balance and accuracy checks.
2. **Stimuli.** All 40 numerical challenges passed. The challenges vary by profile. They include current injection, release, delivery, receptor activation and changes in oxidant input. A pass means the numerical checks passed. It says nothing about whether an intervention is beneficial.
3. **Recovery.** For each profile, three branches started from one accepted state. Oxidant input stayed unchanged in the control and changed by −5% or +5% for one hour in the other two branches. All three then ran for 28 days at the original input. This gives 30 branches and 840 post-pulse model days in total.

| Change during the pulse | Day 3 | Day 7 | Day 28 |
| --- | ---: | ---: | ---: |
| −5% | 10/10 | 0/10 | 10/10 |
| +5% | 0/10 | 10/10 | 10/10 |

Counts show profiles meeting the **direct return** test at each horizon. For each primary stress, damage or capacity indicator, the largest absolute difference from the concurrent control in the final hour must be no greater than 10% of its peak absolute difference up to that horizon, subject to a numerical floor. The floor is one millionth of the control scale, which has a lower bound of 10⁻⁶ in native units.

Both signs passed the full recovery criteria at day 28 for all ten profiles. The tests also check other state differences, reconstructed quantities and the last three daily windows plus their combined window. All 120 calcium windows passed. The largest balance error reached 14.64% of its permitted limit and the largest charge error reached 8.26% of its limit. The three sampled horizons cannot establish the earliest sustained return. In particular, the −5% branch passed the direct test at day 3 and missed it at day 7.

## How to use the package

- `python -I -B -X utf8 run_mn013.py report` reads the archived decisions with the Python standard library. It does no integration.
- `python -I -B -X utf8 run_mn013.py run --output outputs/mn013` starts a fresh 10 ms simulation and compares all 4,727 core state values with the [saved reference](../results/mn013/start.json). It reports the additional molecular columns separately. The maximum scaled difference must be at most 3 × 10⁻⁵ using |new − reference| / (1 + |reference|). Native balance and checkpoint checks run separately.
- The [run guide](RUNNING.md) describes the chloride and current options. A fresh start has not gone through the long preparation. Use the two runners in separate processes. Their checkpoints and protocols are specific to their builds.

The long checks were performed on the identified research build. The public export includes selected results and hashes. The legacy engine’s optional replay dependency remains deferred. The extended example runs with the pinned Python packages alone. It omits the distributed job controller, long trajectories, prepared research checkpoints and unfinished experiment queue. The short run does not reproduce the 72-hour or 28-day protocols. The [older resting-state experiment](../rest/README.md) has its own 26-day finding and remains separately reproducible.

This research release covers part of plan item **N17.3.3**, which remains open. The broader experiment series is in progress. Whole-model calibration against matched human motor-neuron measurements is still missing. These simulations cannot establish a cause of ALS or predict treatment response.

