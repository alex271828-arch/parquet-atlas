# SRP Census 2.0

Census enumerates unlabelled spherical face maps with largest prescribed face size exactly **N**, for each N from 3 through 11. The intended realizations have regular convex faces with unit edges, positive angular defect at each vertex, proper face intersections and a nonempty closed visibility kernel. Coplanar neighbours remain distinct faces. Isomorphic maps, including oppositely oriented descriptions, have one canonical candidate ID. Geometric existence and the number of realizations are questions for the later modules.

## Quick start

On Linux or macOS use Python 3.10 or later, a C++17 compiler (`c++` or `CXX`), system `sort` and the pinned Python dependency. In a new installation, start in this source directory.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B -m unittest discover -s tests
./census all --plan
./census all --output "$HOME/srp/run-001" --workers 32 --deep
```

The launcher uses `CENSUS_PYTHON` if set, then a `.venv` in the package, its parent or the repository root, then the current interpreter. By default it uses the CPUs available to the process. Choose a worker limit with `--workers` when sharing a machine. Run only one writer per output root. The first invocation requires a new or empty directory. Census never consults past runs, reference counts, an Atlas, archived vertex tables or external proof databases.

For a single pass use an independent root. Pass 10 or 8 automatically runs Passes 9 and 7 and the auxiliary exclusions in that root. `--links` is a diagnostic that derives the intended vertex menu without opening a computation or certifying the reductions.

```sh
./census 4 --output "$HOME/srp/squares" --deep
./census 10 --links
```

## Order and admissible vertex words

| Pass | Allowed face sizes | Search |
|---|---|---|
| 11 | 3 through 11 | Marked polygon |
| 9 | 3 through 9 | Marked polygon |
| 7 | 3 through 7 | Marked polygon |
| 10 | 3, 4, 5, 6, 8, 10 | Complementary disks |
| 8 | 3, 4, 5, 6, 8 | Complementary disks |
| 6 | 3 through 6 | Complementary disks |
| 5 | 3, 4, 5 | Complementary disks |
| 4 | 3, 4 | Complementary disks |
| 3 | 3 | Complementary disks |

Every pass regenerates vertex words using positive angular defect, the strict polygon inequality on the spherical link, and the indicated face alphabet. A vertex word containing a resolved maximum cannot enter a later census. A word using only remaining sizes may recur. After Pass 7, the separate `ambient` calculation re-examines marks 7 and 9 in the larger alphabet through 10 and checks inclusion of the independently derived alphabet through 8. This is necessary to justify deleting those sizes in Passes 10 and 8. The program stops on an unresolved proof.

## Stop, inspect and resume

```sh
./census all --output "$HOME/srp/run-001" --status
./census all --output "$HOME/srp/run-001" --resume --workers 16
./census all --output "$HOME/srp/run-001" --verify --deep
```

Use the same selection and root each time. On interrupt allow time for workers to finish checkpointing. A disk pass exports complete collar journals only. An interrupted odd proof uses its committed SQLite intervals on restart. For a bounded disk trial use `--seconds 30` with a single disk pass. Setup, prerequisite proofs, checkpointing and export take additional time. An incomplete search returns nonzero. A successful restart skips verified steps of the same run after checking the stored digests. Source changes, a different runtime or a checkpoint from another run require a clean start. A closed run can be verified again. To add independent canonical labelling to a run begun without it, use `--verify --deep` after completion.

## Output for Filter

The root contains `run.json` with the source and runtime identities, a directory for each pass, the auxiliary proof, and per-stage files under `receipts/`. Only a successful run writes `complete.json`. Keep the run directory intact for resumption or verification.

* `pass-NN/candidates.jsonl` holds one `srp-closed-candidate-v1` record per map with oriented faces, canonical `candidate_id`, provenance and combinatorial counts. Use the ID for cross-references. The row number is local to the catalogue.
* `pass-NN/summary.json` records completion and the catalogue digest. Before handing a pass to the next module require `enumeration_exhausted: true` and the corresponding receipt. The [Filter reader](../filter-2.1/README.md) accepts that pass directory with its explicit `--input` option.
* `pass-NN/link-domain.json` or `pass-NN/collars.json` supplies the computed vertex words. The odd and auxiliary proofs use `proof/nN/result.json` and `coverage.sqlite`. Disk passes record the replayed exclusions in `collar-certificates.jsonl` and completed searches in `coverage/*.done`.

The expensive disk growth and canonicalization run in C++17. Independent collar tests, root searches, export batches and verification blocks use worker processes. Large catalogues use external sorting. The marked-polygon proof distributes interval calculations across processes using FLINT's compiled real-ball arithmetic.

## Verification and mathematical scope

Every completed pass is checked before the sequence continues. Checks include the alphabet, uniqueness, proper intersections of the face cycles, oriented incidence, connected spherical topology, angular defect, vertex links, counts and digests. Use `--deep` for an independent canonical traversal in both orientations. The driver also checks that every disk collar is accounted for exactly once and traces the interval partitions and re-marking records for the geometric proofs. The census remains a computer-assisted candidate enumeration. These consistency checks do not independently reprove every geometric exclusion or the mathematical reductions.

Further details appear in the [disk argument](disk/disk-enumeration.tex), [collar tests](geometry/README.md), [marked polygon argument](marked/README.md) and [closed-kernel lemma](marked/closed-kernel.tex).
