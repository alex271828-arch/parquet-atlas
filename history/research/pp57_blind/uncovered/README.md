# Blind eleven-pentagon reduction

The [mathematical proof](reduction.tex) describes both rectangle certificates and the checkerboard reduction. The only input to the C++ geometry screen is the list of five allowed polygon types. Buckygen 1.1 generates dual triangulations independently from the vertex bounds. No parquet-polyhedron inventory is an input to this reduction.

From this directory compile the three C++ programs using `c++ -O3 -std=c++17`. Use a fresh work directory containing the resulting binaries. Set `src` to this source directory and place `buckygen` on `PATH`.

```sh
set -o pipefail
./square_hinges 256 > rings256
./square_hinges 1024 > rings1024
python3 "$src/rectangle_replay.py" 256 > rectangle_replay.json
buckygen -Ih 68 2> buckygen.log | ./one_sheet selected.pc > one_sheet.json
mkdir paired
(cd paired && seq 0 3 | xargs -P4 -I@ bash -o pipefail -c 'buckygen -IhS68 86 @/4 2> @.log | ../cofacial @.pc @.marks > @.counts')
python3 "$src/audit.py" . > receipt.json
```

The four residues partition one generator invocation. Each of the nineteen order subtotals is reconciled with the generator's own count at that order. The additional Python rectangle replay uses a rational half-angle mesh and direct determinants in three dimensions. Equations retain non-strict bounds throughout, including hinges arbitrarily close to flat.

## Bounded pentagon ordering on live fragments

The side vectors of an equiangular pentagon in cyclic order point along the five fifth roots of unity, up to a common rotation. The real nullspace of its two closure equations has Fourier frequencies zero and plus or minus two. Thus its side lengths are a constant plus the projections of the five regular-star directions onto a vector in the plane. There are ten open intervals of projection directions with strict side order, ten directions modulo a full turn giving ties, and the constant solution. `ordinal.hpp` generates all 21 without trigonometric approximation. It propagates mandatory equalities and strict comparisons through all pentagons observed in the disk and branches on the smallest remaining order domain. Any node-budget cutoff explicitly returns undecided.

The frozen sample and per-disk results are in `output/pp57-blind/uncovered/ordinal_sample.tar.gz`. The reservoir sampled without replacement, with at most 80 disks per regime and exact face count. A disk was eligible only if the observed neighbor across a Z long base already proved that Z unpaired. The run compared against the disk engine's ordinary equality, Z-sum and strict-cycle checker. `ordinal_probe.cpp` also checks all 120 strict rankings of a single pentagon and the undecided verdict on an intentionally budget-limited case. For replay, from this source directory compile `c++ -O3 -std=c++17 ordinal_probe.cpp -o ordinal_probe`, extract the sample archive under a working directory, then run:

```sh
python3 - "$work/sample.jsonl.gz" <<'PY' | ./ordinal_probe 128 > "$work/replay.tsv"
import gzip, json, sys
for i,line in enumerate(gzip.open(sys.argv[1], 'rt')):
    print(i, json.loads(line)['packed'])
PY
cut -d' ' -f1-4 "$work/ordinal128.tsv" > "$work/reference.verdicts"
cut -d' ' -f1-4 "$work/replay.tsv" > "$work/replay.verdicts"
cmp "$work/reference.verdicts" "$work/replay.verdicts"
```

The 3,367 sampled disks had 2–28 faces. All passed both screens. The ordinal search visited at most 12 nodes. `ordinal_report.json` gives the strata and timing. The compatible verdict establishes a consistent weak ordering of observed edges. Actual positive side lengths additionally satisfy the face closure equations.
