# Universal Swift

A single command turns a cyclic face list into a minimum hinge marking and a
checked search for embedded, unit-edge regular-face realizations with nonempty
closed visibility kernel. Each result is EMPTY, COMPLETE or OPEN. The solver
reads no Atlas models or old classifications.

## Run

Install the [pinned environment](../../requirements.txt) and a C++17 compiler.
The launcher selects `SWIFT_PYTHON`, the repository's `.venv`, or `python3` on
the current path, in that order. Some zero-seed checks require Z3 5.3.1.0.
Its shared library is located from the installed wheel. Leave `Z3_LIBRARY_PATH`
unset unless it points to that same version. Native kernels build on first use.
Keep assertions enabled and use IEEE binary64 arithmetic without fast math.

This example extracts one case from the reference data. Run from the repository
root with new output paths.

```sh
u=software/universal-swift/universal-swift
d=work/example
python3 -B tools/records.py extract "$d" --case 3FDE3
"$u" "$d/inputs/3FDE3.json" --plan
"$u" "$d/inputs/3FDE3.json" --out "$d/new.json"
"$u" "$d/inputs/3FDE3.json" --replay "$d/results/3FDE3.json"
```

A single input can be a JSON array, a JSON object with `faces`, or a row of a
Filter JSONL file selected with one-based `--row`. Omit `--out` for JSON on
stdout. A directory input processes the JSON files at its top level. Supply
a new output directory or a replay directory with exactly the same filenames.
Each output is published atomically. A worker's native process can reuse
vertex tables for a fixed search mode. Each input gets fresh domains, search
trees, counters and realization lists. Reports on stdout identify every
unfinished file. Existing outputs are never replaced.

## The four branches

[The marking algorithm](hinges.py) checks that the input is a connected
orientable polyhedral sphere with positive angle defects. It peels stars with
at most three unknown edges. If peeling stops, branch over the first remaining
vertex v and pay its current degree minus three in seeds. The choice of those
incident seeds does not affect the residual graph after v is removed. Searching
by increasing cost gives the minimum k. The reported seeds and order are a
combinatorial witness. A solver can choose an equivalent start for its proof.

| k | Search |
|---|---|
| 0 | [Swift Zero](../swift-zero-experimental/folds.py) uses finite signed folds, interval screening and exact construction. |
| 1 | [Swift One](signed_one.py) uses one marked edge and the shared signed-fold kernel on maps with 3–5 sided faces and at most 63 vertices. Other one-parameter inputs use the [interval angle walk](../swift-one-experimental/interval/walk_one.py). |
| 2 | [Swift Two](../swift-two-experimental/hinge_plan.py) chooses two edges and two further closure constraints. |
| 3 | [Swift Three](../swift-three-experimental/three_plan.py) starts from a triangular face on a degree-five map. |

The [common interval kernel](../swift-two-experimental/hinge.cpp) carries one
signed half-fold per edge. At every vertex it retains only the joint tuples of
bins that pass necessary spherical-link tests. Compatibility at both endpoints
removes unsupported bins. The remaining search alternates subdivision with
interval contraction. Continuous boxes use local rotation bounds and coupled
linear elimination. At a trivalent star the rotation constraint already fixes
the discrete possibilities up to sign. Its table does not need a crossing
test. Signed k=1 and k=3 also intersect orbit intervals in a box of one weak
sign, justified by convex rigidity (Section 6 of the paper).
Mixed signs never imply this symmetry. The [geometry verifier](../swift-two-experimental/hinge_positive.py)
checks surviving terminal boxes, including improper and duplicate placements.

### Certifying repeated witnesses

For a box that overlaps a proved witness, overlap alone is inconclusive.
Swift first tries direct interval elimination. If that leaves a possible
duplicate, the refined verifier forms the Cartesian interval Jacobian
on the hull of the box and the witness in the same frame. It computes
an interval enclosure of the inverse of the midpoint matrix and uses
it as a left preconditioner C. Every row sum of absolute values of
`I - C J` must have upper bound strictly below one.

The hull contains every segment joining the witness to another admissible
root in the box. The mean Jacobian A along such a segment is enclosed in J.
The bound makes C A invertible, so A cannot annihilate a nonzero difference
of the two roots. This proves uniqueness without assuming that the second
root has the symmetries of the witness. A failed bound leaves the terminal
unresolved. On `4FDE37` the check certifies the eighteenth of 24 boxes.

The signed kernel uses the same bound of 3,000,000 discrete nodes plus
bisections on each map. Unresolved geometry or an incomplete cover leaves
the result OPEN. The angle solver has fixed visit limits per walk and only
accepts a walk that covers the original domain. No elapsed-time decision
selects the search. The signed kernels support the face sizes, valences and
dimensions of the tested catalogue. Unsupported inputs can produce an error.
There is no general termination guarantee for classification.

## Records and replay

The `universal-swift-v1` record includes the input SHA-256, candidate ID, k,
marking, engine version, status, certificate and ordered realizations.
All vertex indices in the geometry use the dense numbering in `input_labels`.
The marking uses the original labels. Coordinates are exact under
`coordinates`, or certified enclosures under `coordinate_boxes` together
with the defining equations. Unit edges are used throughout. Proper classes
identify rotations, translations and map automorphisms. Chiral hands count
separately. Interior vertex counts are nondecreasing, with stable ties.

An exit status of zero for a solve requires a global decision. OPEN has
`proper_count=null`, an empty output list and exit code 2. An invalid input
or failed replay is also an error. Only EMPTY and COMPLETE records can be
replayed. Replay regenerates the result from the same input and checks all
fields except elapsed time. For signed searches, individual rows replace
the grouped table projection on cache misses. Replay shares the arithmetic
and geometry of the search. An older universal angle-walk receipt can also
be replayed by its engine schema.

[All nine passes](../../output/universal-swift/all-002/summary.json) · [Reproduction instructions](../../README.md)
