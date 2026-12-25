# Provenance

[Home](../README.md)

## Current package

- [Release 0.12.0](release_0.12.0_changes.json) records the source build, path mapping, export adaptations and hashes for MN01.3.

- [release_0.11.0_changes.json](release_0.11.0_changes.json) — source mapping, reviewed host changes and file hashes for seeded capture.

- [package_manifest.json](package_manifest.json) — every file of the repository except itself, with byte size and SHA-256; `verify_package.py` fails on any mismatch.
- [release_0.10.1_changes.json](release_0.10.1_changes.json) — files changed in 0.10.1, with the SHA-256 of 0.10.0 and of 0.10.1 and the reason.
- [release_0.10.0_sources.json](release_0.10.0_sources.json) — origin of every file of 0.10.0: unchanged from the 0.9.0 release (with its 0.9.0 path), or new or changed in 0.10.0, with the SHA-256 of the origin and of the published file.
- [../rest/host_extension.json](../rest/host_extension.json) and [../rest/engine_changes.json](../rest/engine_changes.json) — the original host edits and the 0.11.0 capture extension, their hashes, and the configuration entries that change with them.
- [../rest/source_provenance.json](../rest/source_provenance.json) — origin of the engine files in the research project (paths `rest_runtime/…` of 0.9.0 are now `engine/…`).
- [nct_analyzers.json](nct_analyzers.json) — origin of the nuclear-transport readers in `tools/nct_analyzers`.

## Historical records

These files describe earlier releases and are kept unchanged; paths `data/<component>/…` in them refer to components that are now in `engine/data/<component>/…` or available at the [v0.9.0 tag](https://github.com/osmirnoff02-cloud/motoneuron/tree/v0.9.0).

- [source_manifest.json](source_manifest.json), [validation.json](validation.json), [source_recheck.json](source_recheck.json), [static_checks.json](static_checks.json) — the earlier tested export.
- [public_path_map.json](public_path_map.json) (0.5.0), [publication_path_map.json](publication_path_map.json) and [parallel_release_merge.json](parallel_release_merge.json) (0.4.0), [data_requests_validation.json](data_requests_validation.json) (0.4.0).
- Provenance records of stages 0.3–0.8 (acid, phase, redox, waveform, six-topic) are at the [v0.9.0 tag](https://github.com/osmirnoff02-cloud/motoneuron/tree/v0.9.0/provenance).

## License history

- [Original project mission](MISSION.md)
- [Publication record and release checklist](PUBLICATION_CHECKLIST.md)
- [license_transition_0.2.0.json](license_transition_0.2.0.json) — adoption of the research and commercial-use terms. Its license hash identifies the original 0.2.0 license file.
- [license_notice_2026-11-15.json](license_notice_2026-11-15.json) — removal of the named copyright notice from the current license file after 0.7.0, with hashes before and after.
- [AGPL-3.0-0.1.2.txt](AGPL-3.0-0.1.2.txt) — unchanged historical license.
- [license_adoption.json](license_adoption.json) — the earlier 0.1.1 adoption event, not the current license or current rightsholder information.
