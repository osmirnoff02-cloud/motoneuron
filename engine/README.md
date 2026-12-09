# Frozen REST-FIX-005 runtime

These publication copies preserve the scientific calculation sources pinned by the original rest experiment. Filename/import changes and optional NEURON loading follow the existing publication adapters. The executable entry point is [run_rest.py](../run_rest.py); see [instructions](../rest/README.md) and [source provenance](../rest/source_provenance.json). Historical wrappers within this tree are not standalone public commands.

**0.10.1:** `data/2026-12-01-rest-equilibrium/run_rest_fix.py` compares the solved block reference of the mitochondrial renewal module with the sealed values within 1e-9 relative (`REFERENCE_RTOL`) instead of exactly, so that the engine builds on other processors; see [release notes](../docs/RELEASE_0.10.1.md).
