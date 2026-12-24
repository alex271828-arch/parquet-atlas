# SRP Atlas 1.62

Open the [Atlas](../output/atlas-1.62/SRP%20Atlas.html) locally in a browser.
The original page and its [summary](../output/atlas-1.62/summary.json)
identify the source as Sequence 1.0 and record 8,954 decisions. The
[Sequence 1.2 run](../output/swift/catalogue.csv) has one additional
EMPTY map, `5FDE5397`. Both runs give the same 353 realized maps and
1,446 unit-edge realizations. The Atlas displays 18 prisms and antiprisms
in the two infinite families, leaving 335 maps and 1,428 realizations
in the finite catalogue.

The [identifier table](../output/atlas-1.62/identifiers.csv) connects
each Atlas entry to its Sequence 1.2 record. Match the map by
`candidate_id` and the realization by `swift_id`. This preserves both
hands of each chiral pair even when the order of entries with the same
number of interior vertices differs. For example, J85 is `4.[68].1`
in the Atlas and `4FDE176-1` in the [coordinate tables](../output/coordinates/coordinates.html).

## Verify the correspondence

Run the commands from the Sequence directory. This first check uses
only the Python standard library.

```sh
python -B atlas/check_atlas.py --volumes output/coordinates/volumes.json
```

The checker verifies the Atlas digest, all 8,955 Swift decisions and
the identifier table. It compares every stored realization, vertex
configuration, coordinate frame, constant and labelled vertex with the
Sequence data. It also compares each volume formula, decimal and MathML
expression with the Atlas.

## Recompute volumes and cuts

Use the [paper environment](../requirements-paper.txt) described in the
[installation instructions](../README.md). The first command computes
J85 alone. The second computes all volumes from the oriented face cycles
and [algebraic coordinates](../output/coordinates/coordinates.json).

```sh
python -B atlas/volumes_run.py --atlas-id '4.[68].1'
python -B atlas/volumes_run.py --workers 3 --out work/volumes.json
cmp work/volumes.json output/coordinates/volumes.json
python -B atlas/check_atlas.py --mirrors --cuts all --volumes work/volumes.json
python -B -m unittest discover -s atlas
```

For J85 the volume is `((2*b + 1)*(q + 1) - 2)/(6*c)`, approximately
3.6012220097339303125. The full calculation reproduced the
[volume file](../output/coordinates/volumes.json) byte for byte.

The numerical geometry checks recover 252 mirror pairs and 2,716 cuts.
Of these cuts, 2,713 belong to the finite catalogue and three are the
equators of the octahedron (`antiprism-3`). For a single example use
`--cuts '11.[1].1'` in place of `--cuts all`. The
[paper checks](../research/README.md) give further tests of the catalogue,
including the numerical tolerances for the cuts.
