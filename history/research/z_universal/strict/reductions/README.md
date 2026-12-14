# Simultaneous contractions for d ≥ 3

[Five-page proof](../../../../output/pdf/pass-z-simultaneous-contractions.pdf) · [AMS-LaTeX](note.tex) · [Totals](../../../../output/z-universal/strict/reductions/summary.json) · [Parents](../../../../output/z-universal/strict/reductions/roots.jsonl) · [Zero edges and assignments](../../../../output/z-universal/strict/reductions/assignments.jsonl)

The structural calculation starts from the 833 recorded pass Z maps with rectangles and deficit at least three. It assumes realizability of the inputs. The [separate d = 12 census](../growth/README.md) starts from the angle words alone.

## Reproduction

From the project root with Python 3.10 and python-flint, run

```sh
python3.10 research/z_universal/strict/reductions/catalogue.py
```

[reduce_maps.py](reduce_maps.py) detects every three-dimensional contraction under fixed edge directions whose remaining facets are on the alphabet T, A, R, Z, P. Its input is the list of cyclic vertex and angle words. It allows triangles, pentagons and whole strips to disappear together. Zero or positive is a shared status on every pentagon. Positive pentagon sides can have different lengths. The exact test uses [direct.py](../../openings/direct.py) on the quotient.

Each parent row has a stable number in the ordering by vertex count, facet count, sorted facet names and full canonical traversal. Each target row uses the original catalogue identifier and gives one set of vanishing edges for every reachable terminal map, including an empty set when the original is terminal. The vertex numbers are those of the original catalogue record. The program checks the transitivity of the computed relation and verifies that the terminal choices for the 120 lower-bound witnesses are pairwise disjoint. The matching upper bound uses one of two alternatives for the single remaining target after 119 forced choices. An assigned family size depends on how ties are broken.

Of the 833 targets, 761 have a proper smaller parent, including 739 which can retain every pentagon. Of the 72 terminal targets, 69 have only the two constant bit patterns. One more has no proper support leaving four area faces. Each of the last two has one combinatorial contraction but its lengths fail.

## The tripod at d = 3

[tripod.py](tripod.py) constructs the tripod independently of the catalogue from the triaugmented dodecahedron. It verifies the coordinates, face angles and strict support over the exact source field. [Coordinates and labelled map](../../../../output/z-universal/strict/reductions/tripod.json) use the vertex index in the coordinate list, starting at zero. This verifies existence. Exhaustion of d = 3 remains open in the new approach.

```sh
python3.10 research/z_universal/strict/reductions/tripod.py --output output/z-universal/strict/reductions/tripod.json
```

To rebuild the illustrations and note, from this directory use

```sh
python3.10 diagrams.py > tripod.tex
tectonic --outdir ../../../../output/pdf note.tex
```

The published PDF is named `pass-z-simultaneous-contractions.pdf`.

## Rigidity and the exact terminal test

[Proof](../../../../output/pdf/pass-z-terminal-rigidity.pdf) · [AMS-LaTeX](rigidity.tex) · [Comparison](../../../../output/z-universal/strict/reductions/propagation.json) · [Small witnesses](../../../../output/z-universal/strict/reductions/local-rank.json)

The theorem holds at every deficit with both R and Z. A terminal can change its edge lengths with fixed edge directions and unchanged pentagon shapes only by scaling, except for the sum of two equilateral triangles giving RRTTZZ. With pentagons absent, nullity one is also sufficient for terminality. For a partial patch of whole faces, `patch_nullity(faces)` in [propagation.py](propagation.py) freezes the boundary and all P edges. Positive nullity precludes a terminal continuation outside the exception. The [local test](local_rank.py) finds a witness on at most six faces in 346 recorded maps. Witness indices are zero-based in each original map.

For any realizable whole map, `inspect(faces)` tests for the existence of a proper contraction. It collapses the directed implication graph on edge status bits, tries each sink and forces further zeros using exact linear separation. No list of parents is needed. It returns one set of zero edges when a proper parent exists. Only the comparison driver reads the earlier archive. To repeat both comparisons from the project root with NetworkX and python-flint installed, run

```sh
python3.10 research/z_universal/strict/reductions/propagation.py
python3.10 research/z_universal/strict/reductions/local_rank.py
python3.10 research/z_universal/strict/growth/rank_controls.py
```

The comparison agrees on 761 reducible maps, 69 maps decided terminal by bits alone, two decided by forced metric zeros and one admitting only planar limits. These are structural calculations on the recorded maps. The [separate growth census](../growth/README.md) produces its inputs from the alphabet and does not assume exhaustiveness of this archive.

## Elementary contractions

[Proof and controls](../../../../output/pdf/pass-z-elementary-openings.pdf) · [AMS-LaTeX](elementary.tex) · [Summary](../../../../output/z-universal/strict/reductions/elementary.json) · [Inverse procedure](../growth/TERMINALS.md)

[The minimal-mask generator](elementary.py) computes all inclusion-minimal admissible zero sets using graph sinks and exact linear separation. Its function `covers(faces)` needs a realizable input map only. The separate command-line measurement starts from the archive, closes under these contractions, and records the local fibers and dimension changes. With `--check-masks` it also independently enumerates binary supports and verifies agreement of every minimal set.
