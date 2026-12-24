# Reproducing the classification

Start in the Sequence directory with the [environment](README.md#installation) active. Run each example in a fresh destination. Keep the reference files in `output/` unchanged.

## Use the reference run

The package includes the [Census receipts](output/census/receipts/), all [Filter survivor lists](output/filter/), the [Swift decisions](output/swift/results.zip) and the [coordinate export](output/coordinates/). F and FE are gzip-compressed. FDE is directly readable by Universal Swift. The large Census search trees, raw candidate files and Filter decision journals can be regenerated with the full calculation below.

To restore every Swift input and decision and all individual coordinate tables, run

```sh
python -B tools/records.py --extract work/reference
python -B -m srp.coordinates.audit work/reference work/reference/coordinates
cmp work/reference/coordinates/audit.json output/coordinates/audit.json
```

The extractor takes each input verbatim from its FDE row, verifies its hash, and writes the corresponding archived decision. It reconstructs the `tables/` paths in [realizations.csv](output/coordinates/realizations.csv) from the combined export. The audit evaluates the algebraic expressions at 384-bit precision and compares labelled distances, unit edges and orientations.

### A single realization

The snub square antiprism J85 is `4.[68].1` in the Atlas and `4FDE176-1` in the coordinate export. To replay its map, generate its formulas and calculate its volume, run

```sh
./universal-swift work/reference/inputs/4FDE176.json --replay work/reference/results/4FDE176.json
./swift-coordinates work/reference --id 4FDE176-1
python -B atlas/volumes_run.py --atlas-id '4.[68].1'
```

### Sample replays

After extraction, the following sample exercises one COMPLETE and one EMPTY decision for each search. The pairs are ordered by search method, starting with the fold tree, followed by the one-angle walk and the signed searches for one, two and three seeds.

```sh
set -e
for id in 3FDE1 5FDE1553 6FDE26 6FDE81 4FDE90 5FDE3080 4FDE118 4FDE73 3FDE11 4FDE183
do
    ./universal-swift "work/reference/inputs/$id.json" --replay "work/reference/results/$id.json"
done
```

### Repeating later stages

Each line of the following block can be run independently after extraction. The first repeats all 8,955 decisions. The second generates new coordinate tables from the archived decisions. The third starts a fresh Swift calculation from the nine FDE lists. For new calculations choose the worker count for the local machine.

```sh
./universal-swift work/reference/inputs --replay work/reference/results --jobs 8
./swift-coordinates work/reference --out work/regenerated --jobs 8
./universal-swift output/filter --pass all --out work/resolved --jobs 8
```

Check newly generated coordinates with `python -B -m srp.coordinates.audit work/reference work/regenerated`. The [Atlas guide](atlas/README.md) covers comparison with the viewer, volumes, mirror partners and cuts. See the [research guide](research/README.md) for all remaining calculations in the paper.

## One complete pass from scratch

```sh
set -e
./census 3 --output work/census --workers 2 --deep
./filter 3 --input work/census --output work/filter/pass-03 --workers 2
./universal-swift work/filter --pass 3 --out work/swift --jobs 2
./swift-coordinates work/swift --out work/coordinates --jobs 2
python -m srp.coordinates.audit work/swift work/coordinates
```

Pass 3 gives 11 maps and 17 realizations. Open `work/coordinates/coordinates.html` for the offline tables. The same tables are in `coordinates.json`, with per-map and per-realization CSV indexes. To print one table, run `./swift-coordinates work/swift --id 3FDE10-3`.

## All nine passes

These commands use fresh directories under `full/`. The first command prints the proof order, including the auxiliary odd-face check. Full enumeration and filtering are large computations. Set the worker count to suit the machine. Each command uses local processes.

```sh
set -e
./census all --plan
./census all --output full/census --workers 8 --deep
./filter all --input full/census --output full/filter --workers 8
./universal-swift full/filter --pass all --out full/swift --jobs 8
./swift-coordinates full/swift --out full/coordinates --jobs 8
python -m srp.coordinates.audit full/swift full/coordinates
```

## Following the proof in the source

1. [Census](srp/census/census.py) checks that each search has exhausted its domain. Keep its receipts and journals. The pass order is 11, 9, 7, 10, 8, 6, 5, 4, 3.
2. [Filter](srp/filter/filter.py) binds each candidate list to its Census receipt. It writes one decision for each parent. An inconclusive test retains the map. A rejection needs evidence that can be replayed.
3. Swift [checks the Filter receipts](srp/swift/swift.py) and records the original FDE rows, their digests and the decision files. Match by `candidate_id`, which binds the labelled face cycles. The row digest also covers source metadata. A code change in Census can therefore change a row digest without changing the map.
4. [Coordinates](srp/coordinates/inputs.py) requires complete coverage of a run. Only EMPTY and COMPLETE settle a map. Missing rows, OPEN decisions and errors are fatal to a full export. The input labels and the Swift realization IDs are retained. Tables are ordered by increasing number of interior vertices, preserving the order of ties.

### Swift

Swift [orients the map and computes its minimum marking](srp/swift/hinges.py) once. The number `k` counts the minimum initial hinge markings for propagation by the three-unknown rule. It determines the search together with the face sizes and the number of vertices.

* At `k = 0`, the [finite fold tree](srp/swift/zero.py) develops exact poses.
* For `k = 1, 2, 3`, the [signed cover](srp/swift/signed.py) handles the supported maps on triangles, squares and pentagons with at most 63 vertices. A [propagation plan](srp/swift/signed_plan.py) specifies the seeds and closures for the [compiled search](srp/swift/hinge.cpp). Each surviving terminal needs a [geometric decision](srp/swift/terminals.py).
* At `k = 1`, a larger face or vertex count calls the [one-angle walk](srp/swift/angle.py). Its [compiled search](srp/swift/walk.cpp) covers the full parameter circle.
* An unsupported marking or an inconclusive terminal leaves the case OPEN. There is no fallback solver.

The searches share [embedding, kernel and congruence tests](srp/swift/geometry.py). The interval searches share [root certification](srp/swift/isolation.py) and [outward-rounded arithmetic](srp/swift/interval.hpp). Floating-point proposals alone cannot settle a map. Proper isometries identify realizations, so the two hands of a chiral body remain separate.

### Coordinates

[Indexed roots](srp/exact/roots.py) recover exact scalars with the specified conjugate. For a [jointly isolated system](srp/coordinates/boxes.py), the engine first tries individual algebraic values. Substitution and membership in the isolating box must both succeed. Otherwise the joint system and its isolating data remain the exact definition.

The engine tries [regular rings and other simple frames](srp/coordinates/frames.py). It seeks [shared constants](srp/coordinates/constants.py) in the available fields and square-root extensions. Explicit formulas are checked by exact evaluation in the chosen frame. The [audit](srp/coordinates/audit.py) rereads the printed expressions and checks interval consistency of every labelled distance, unit edges and an oriented tetrahedron.

## Replay of the new pass 3 calculation

```sh
./census 3 --output work/census --verify --deep
./filter 3 --input work/census --output work/filter/pass-03 --replay all --workers 2
./universal-swift work/swift/inputs --replay work/swift/results --jobs 2
python -m srp.coordinates.audit work/swift work/coordinates
```

Swift recomputes the marking and choice of method from the input. Replay compares all decision fields except elapsed time. For the signed cover, replay uses the ungrouped enumeration. To examine a single map use `./universal-swift work/filter/pass-03/3FDE.jsonl --row 10 --plan`. Omit `--plan` to solve it.

The [record writer](srp/swift/swift.py) preserves the published schema names and realization IDs. Fold IDs follow discovery order. Interval IDs follow display order. Every output is sorted by increasing number of interior vertices, with ties in discovery order. A schema name identifies a certificate format and never selects executable code.

The shared code outside the four stages comprises the [labelled map format](srp/maps.py), [exact arithmetic](srp/exact/), [C++ build cache](srp/native.py) and [thread settings](srp/cli.py). The cache key includes kernel sources, local headers, compiler version, flags and platform. Set `SRP_KERNEL_CACHE` to use another private cache. Census compiles its disk search inside the run directory. Tests, reference data and generated tables play no role in selecting a proof.

See the [verification record](VERIFICATION.md) for the scope of the regression checks.
