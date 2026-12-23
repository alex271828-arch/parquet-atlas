# Provenance of the reference data

[SHA256SUMS](../SHA256SUMS) covers the distribution, including the runnable entry points. The [source inventory](original-sources.sha256) records the source tree used before preparation for deposit. It is retained for comparison with that tree. Its paths and digests refer to the original calculation.

## Code

The mathematical implementations come from Census 2.0, Filter 2.1, Universal Swift and Coordinates. The names of the branch directories reflect the source layout. Their entry point is `software/universal-swift/universal-swift`. The shared code under `tor-1.0` and `swift-one-experimental/vendor` supplies libraries used by the solver. No separate solver fallback is run.

The deposit changes interpreter discovery and library paths, the Filter scheduler configuration and its tests, and the accompanying instructions and manifests. The original cluster addresses and identity paths are omitted. The local wrapper accepts optional workers through an explicit configuration. The shared coordinates reader defaults to the included FLINT adapter. The former wrapper verification for a preliminary comparison is superseded by the distribution and run checks in [tools](../tools/).

The [as-run Swift manifest](../output/universal-swift/all-002/SOURCE.sha256) contains 616 source hashes. [check_runtime.py](../tools/check_runtime.py) compares them with the solver implementation, the [archived launcher](launcher-as-run.txt), and the Python bindings supplied by the installed `z3-solver==5.3.1.0` wheel. Using the matching external wheel keeps the Python bindings and shared library together. The portable launcher selects the active environment. The environment strings in the original summary reflect the packages visible to each coordinator.

## Data

| Directory under `output/` | Contents |
|---|---|
| [srp-census-2.0/run-002](../output/srp-census-2.0/run-002/) | Completion record, nine pass receipts and the auxiliary exclusion receipt |
| [srp-filter-2.1/run-001](../output/srp-filter-2.1/run-001/) | Input selection, all pass and stage summaries, compressed F and FE lists and the original FDE lists |
| [universal-swift/all-002](../output/universal-swift/all-002/) | Original input and result digests, full decision records in `results.zip`, case manifest, summary and a CSV index with machine and local path columns removed |
| [swift-coordinates/all-002](../output/swift-coordinates/all-002/) | New export from these 8,955 decisions, including the full coordinate audit, HTML, combined JSON and indices |
| [atlas-1.62](../output/atlas-1.62/) | Original offline Atlas, its checksum metadata and the correspondence to this run |

The Census receipts bind the original catalogues and intermediate proof files by hash. The multi-million-row Census catalogues, per-candidate Filter journals and execution logs are omitted. To inspect individual exclusions, regenerate those stages with the [full calculation](../REPRODUCE.md). The `sha256` fields in the F and FE reports refer to the uncompressed byte streams. A Swift input is one FDE row with its line terminator removed. The extractor restores names of the form `results/3FDE1.json`. It can also reconstruct the individual `tables/` files in the coordinate CSV index from `coordinates.json`.

The archived Atlas has 8,954 decisions. The additional map in this calculation, `5FDE5397`, has status EMPTY. The [Atlas check](../software/atlas-1.62/check_atlas.py) compares both sets of candidate IDs and every positive witness. The offline Atlas is kept intact because several independent mathematical checks identify it by its original digest.
