# Experiments

[MN01.3](../docs/RELEASE_0.12.0.md) has a separate [short simulation and recovery report](../docs/RUNNING.md#mn013). Its ongoing research series is excluded from the completed experiments below.

[Home](../README.md) · [Running guide](../docs/RUNNING.md)

**Separate MN01.3 study** · [UNC13A splice correction after a deficit](unc13a-splice-correction/README.md) · [Interactive figures](https://motoneuron.ai/research/unc13a/). The analysis uses saved observations from the research series of the release 0.12.0 model. Rerunning the integration needs the research dispatcher, which is outside this package.

**Separate MN01.1 study** · [STMN2 delivery and recovery](stmn2-delivery/README.md) · [Interactive figures](https://motoneuron.ai/research/stmn2/). The preliminary analysis uses saved summaries from a separate research build. The table below covers the release engine.

| Experiment | Entry point | Start state | Reference check |
| --- | --- | --- | --- |
| Resting state: 72 h rest window | `run_rest.py rest` | `rest/checkpoint_1448h.json` | final state against `rest/checkpoint_1520h.json`; rest criteria (`verdict.json`) |
| Resting state: one-hour ±5 % oxidant pulse (smoke) | `run_rest.py smoke --smoke-seconds 3600` | `rest/checkpoint_1520h.json` | `tests/check_smoke.py` against `rest/verification_reference.npz` |
| Resting state: pulse and 28 days of recovery | `run_rest.py recovery --days 28` | `rest/checkpoint_1520h.json` | recovery criteria (`verdict.json`) |
| Resting state: complete preparation 0–1520 h | `run_rest.py prepare` | fresh state at hour 0 | initial right-hand side against `rest/initial_rhs.npz`; rest criteria of the last window |
| [Experiment 02: TDP-43 production → KCNQ2 → firing threshold](tdp43-kcnq2-threshold/README.md) | `experiments/tdp43-kcnq2-threshold/run_experiment.py` | `tdp43-kcnq2-threshold/start/` | `check` command; `check_reproduction.py` against the reference |
| [Experiment 03: STMN2 under reduced TDP-43 production, and its return](tdp43-stmn2-recovery/README.md) | `experiments/tdp43-stmn2-recovery/run_experiment.py` | `tdp43-kcnq2-threshold/start/` | rule checks; `check_reproduction.py` against the reference |
| [Experiment 04: TDP-43 leaves the nucleus through the pore](tdp43-nuclear-leak/README.md) | `experiments/tdp43-nuclear-leak/run_experiment.py` | `tdp43-kcnq2-threshold/start/` | leak checks; `check_reproduction.py` against the reference |

Commands, costs and outputs: [rest/README.md](../rest/README.md) and [docs/RUNNING.md](../docs/RUNNING.md).

[Optional seeded capture](../docs/RELEASE_0.11.0.md) is available through `Engine.run_block`. The [paired one-second check](../tests/check_seeded_capture.py) exercises this option separately. Experiments 02–04 retain their original protocols without capture.

Experiment 01 (early calcium, calpain and TDP-43 response) and the reference experiments of the 0.7.0 and 0.8.0 engines are available at the [v0.9.0 tag](https://github.com/osmirnoff02-cloud/motoneuron/tree/v0.9.0/experiments).
