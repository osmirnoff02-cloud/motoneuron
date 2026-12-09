# Third-party materials and attribution

Codex, 2026-11-13. [Home](README.md).

Python packages are installed as dependencies; their source distributions, binaries and licenses are not replaced by this project's license decision. Exact installed versions are pinned. Package metadata can be inspected with `python -m pip show PACKAGE`.

The copied scientific code retains original author annotations and paths. Some inputs encode numbers or derived recipes from published work; those annotations, URLs and source limitations are retained. The source-link index is not a legal clearance statement. Review attribution and redistribution terms of derived third-party data and any adapted equations/code before public release. No publisher PDFs or software installers are bundled.

On 2026-11-14, after publishing 0.1.2 under AGPL-3.0-only, the user selected noncommercial-research/commercial-agreement terms for releases from 0.2.0. Third-party licenses and prior AGPL permissions continue to apply. See [licensing scope](docs/LICENSE_SCOPE.md).

A complete scientific contributor list has not been asserted. Code was developed with AI assistance. Do not list Codex or Claude as human scientific authors, and do not infer collaborator consent from a name in a cited paper.

## Blue Brain / EPFL creatine-kinase adaptation

The header of [creatine.py](engine/data/2026-10-28-donor-energy-integration/creatine.py) attributes CKc_n to BlueBrain/metabolism-in-aging, commit1204a605a8d2397f2b78952f74d163df217ed2f9, Polina Shichkova, Copyright2023/2024 Blue Brain Project/EPFL. Its [Apache-2.0 license](engine/data/2026-10-28-donor-energy-integration/LICENSE_BlueBrain.txt) and [adaptation notice](engine/data/2026-10-28-donor-energy-integration/NOTICE.txt) are included unchanged from the source workspace. They were referenced in the code header but omitted from the 0.1.2 export; 0.2.0 restores these accompanying files. The new research license does not restrict the independently licensed Apache material.


## Blue Brain / EPFL GLUT/HK adaptation (0.7.0)

[carbon.py](engine/data/2026-11-15-donor-carbon/carbon.py) adapts GLUT/HK expressions from BlueBrain/metabolism-in-aging, commit 1204a605a8d2397f2b78952f74d163df217ed2f9, Copyright 2024 Blue Brain Project/EPFL, Apache-2.0. The [license](engine/data/2026-11-15-donor-carbon/LICENSE_BlueBrain.txt) and [adaptation notice](engine/data/2026-11-15-donor-carbon/NOTICE.txt) accompany the code. The research license does not restrict this independently licensed material.

## Engine runtime and derived geometry

The additional runtime preserves author annotations and the Apache-2.0 notices for the CK and GLUT/HK adaptations. Geometry tables contain numerical reductions and morphometry derived from the cited NeuroMorpho/Ziller sources; original SWC files are not bundled. Original source names, source hashes and scenario limitations are retained in the tables. The conditional 20 µm soma and water fractions are model assumptions. Dependencies and optional NEURON are installed separately under their own terms.

## 0.10.0 package layout

The code adapted from Blue Brain Project/EPFL is part of the engine in `engine/data/`. Its Apache-2.0 license and adaptation notice files are copied unchanged next to it, so the links above point to `engine/data/`.
