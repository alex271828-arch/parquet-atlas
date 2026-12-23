# Swift Coordinates

[Open the completed tables](../../output/swift-coordinates/all-002/coordinates.html) · [JSON](../../output/swift-coordinates/all-002/coordinates.json) · [Index](../../output/swift-coordinates/all-002/realizations.csv) · [Verification](../../output/swift-coordinates/all-002/audit.json)

Swift Coordinates reads [Universal Swift](../universal-swift/README.md) decisions and produces exact unit-edge coordinates for every proper realization. It runs after classification. The input supplies the face cycles and certified geometry. No old Atlas coordinates, published models or Forge witnesses enter the calculation.

## Usage

From the project root, print one body, all realizations of one map, or a single raw decision.

```sh
c=software/swift-coordinates/swift-coordinates
s=work/decisions
python3 -B tools/records.py extract "$s"
"$c" "$s" --id '4FDE176-1'
"$c" "$s" --case 4FDE37
"$c" "$s/results/4FDE176.json" --json
```

A local ID such as `3FDE8-1` means Swift realization 1 of that map. Use the [Atlas lookup](../../output/atlas-1.62/identifiers.csv) to translate a displayed ID to a local one. The options `--case` and `--id` can each be repeated. With `--json` the terminal output is an array of the selected tables. Without `--out`, EMPTY maps are identified in text mode and contribute no tables in JSON mode.

To generate a complete edition in a new directory, run

```sh
"$c" "$s" --out work/new-coordinates --jobs 8
```

To continue interrupted work, repeat the same command with `--resume`. You can change the number of workers. The selection, source geometry, engine format and checksums of completed tables must agree. Workers publish one realization at a time by atomic rename. Only a complete batch publishes combined tables. For a smaller edition, use `--case` with `--out`.

### Input choices

* A full run directory like `work/decisions` includes raw decisions and original inputs. The reader checks the manifest and result digests when present. It matches candidates by `candidate_id`. A sibling `realizations.json` can supply stable Atlas identifiers and ordering after agreement on the full geometry. The optional `comparison.csv` provides a further check on the correspondence.
* A standalone `realizations.json` export contains the face cycles and positive records. Its scope is the COMPLETE maps in that file.
* A raw result or results directory needs the original face lists. The engine looks for sibling inputs or accepts `--inputs PATH` pointing to the original JSON, Filter JSONL or input directory. Raw decisions are checked against the input SHA-256. Without Atlas metadata, the engine uses local IDs and stable Swift order within each interior count.

The reader rejects OPEN, ERROR, incomplete or inconsistent decisions. An EMPTY decision has no coordinate rows. Every export orders realizations within a map by increasing number of interior vertices with stable ties. Local realization IDs are independent of list position.

## Output

* `coordinates.html` is a self-contained offline viewer with native MathML. Search by case, local ID or Atlas ID. Change vertex labels using the selector. A URL fragment such as `#4FDE176-1` opens one table directly.
* `coordinates.json` is the list of positive maps with face cycles and ordered realization tables. Each table is also available as `tables/CASE-ID.json`.
* `catalogue.csv` accounts for every input map. `realizations.csv` gives the correspondence, source form, explicit root count and individual file path. `summary.json` gives totals.
* `selection.json` records the digest used for resuming. `audit.json` is written by the separate verification command below.

In JSON, `vertices[i].label` is the dense Swift index. Its original label is `input_labels[i]` and its Atlas label, where available, is `to_atlas_labels[i]`. The coordinates follow Swift order. The triples use `+`, `-`, `*`, `/`, `**`, `sqrt` and the preceding constants. Polynomial coefficients run from the constant term to the leading coefficient. An approximate value and rational isolating interval identify the intended real root. The stored FLINT index is one-based in FLINT's ordering.

## Exactness and simplicity

[engine.py](engine.py) reuses the project's [frame search and shared-constant arithmetic](../srp-coordinates/). It tests up to three numerically ranked frames and includes the original pose. It skips costly alternatives that introduce large extensions or many more constants than a short radical presentation. It counts the definition cost, the vertex expressions and additional root declarations. The search is heuristic. Every accepted frame is built with exact positive lengths and a right-handed basis. Mirror partners retain their hands.

For the odd regular rings, [rings.py](rings.py) uses the base centroids, a unit chord and the multiple-angle recurrence for q = cos(π/n). It matches each signed component exactly. For both ordinary and ring tables, the engine evaluates the serialized formulas and compares every component with the exact transformed input.

The two supported enclosure conventions are the reflection frames emitted by Swift for triangles and squares. [boxes.py](boxes.py) eliminates linear constraints over the rationals and chooses a basis of the full span of the squared chord equations. An exact contraction bound for the preconditioned quadratic system proves existence and uniqueness in a rational cube. A second, much tighter cube maps inside all the supplied Swift intervals. Numerical recognition proposes algebraic values. Exact substitution, interval membership and all face chords check each successful reconstruction.

When separate low-degree constants are unavailable, `quality=exact-implicit` specifies the unique real tuple solving those equations in the displayed cube. Its affine vertex expressions and isolating system are exact. The frame is the original Swift reflection frame. The seven such tables in the completed run each use a box of radius 10⁻⁶. Future Swift enclosure formats require their own equation reader.

## Environment and tests

The launcher checks `SRP_COORDINATES_PYTHON`, `SWIFT_PYTHON`, the repository's `.venv` and `python3` in that order. See the [setup instructions](../../README.md) for matching FLINT headers. After generating the new tables above, run

```sh
python3 -B -m unittest discover -s software/swift-coordinates
python3 -B software/swift-coordinates/audit.py work/decisions work/new-coordinates
```

The audit takes the same source and optional `--inputs` and `--case` selections as generation. It rereads the tables, verifies their checksums and indices, evaluates expressions with 384-bit Arb arithmetic, and checks labelled squared distances, unit edges and signed tetrahedral volumes against Swift. For implicit tables it also checks the original coordinate bounds. This is a consistency check in addition to the exact identities checked during generation. Existence and exhaustion rely on Swift's decisions.
