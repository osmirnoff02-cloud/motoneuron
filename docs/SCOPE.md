# Scope of the exported project

[Home](../README.md) · [Validation](VALIDATION.md) · [Assumptions](ASSUMPTIONS.md)

The package contains two separate models. Their checkpoints and protocols are not interchangeable.

- **REST-FIX-005** in `engine/`, run through `run_rest.py`, `rest_model.py` and the drivers of Experiments 02-04. Checkpoints, references and long protocols are included.
- **MN01.3** in `mn013/`, run through `run_mn013.py`. The package includes a short run from fresh inputs and the archived decisions of the long checks. It omits prepared checkpoints and long trajectories, so the 72-hour and 28-day protocols cannot be rerun from it.

The data directories under `engine/` and `mn013/` retain actual import dependencies. Their historical scripts are not standalone public applications: some expect omitted raw files or optional NEURON mechanisms. Use the supported entry points. The 0.8.0 engine and `run_demo.py` are available at the [v0.9.0 tag](https://github.com/osmirnoff02-cloud/motoneuron/tree/v0.9.0).

| Research direction | Scope in this package |
|---|---|
| TDP-43, RNA, translation, nuclear transport | Selected mechanistic/phenomenological modules in the integrated model; human rates and absolute pools remain uncertain |
| Calcium, KCNQ, Na/K/Cl, pump and energy | Both models. MN01.3 adds explicit KCC2 and NKCC1 chloride transport and an optional slow Kv7 component |
| Terminal recycling and proteostasis | Conditional coupled modules and bookkeeping; not a validated full neuromuscular system |
| TMEM106B/lysosomes, iron/GPX4, microglia and membranes | Broader research directions; this snapshot does not claim complete validated implementations of each direction |
| Resistant/vulnerable, oculomotor and Onuf neurons | Requires comparable functional measurements; transcript differences alone are insufficient; no validated three-pool predictive model is provided |
| RNA-seq and proteomics reanalysis | Original raw files and full processing pipelines are not part of this first computational-model release |

The export is a fixed research snapshot, not the whole evolving project. Later results must be versioned separately. Long historical runs are supplied as selected summaries with source hashes; they were not all rerun during export. A fresh brief reproduction cannot retroactively validate all previous trajectories.

NEURON is optional and is not installed or needed by the supported entry points. Its compiled mechanisms are not distributed here. No fake NEURON simulator or replacement numerical output is supplied.
