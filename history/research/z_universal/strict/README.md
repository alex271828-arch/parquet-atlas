# Strict rectangle-free pass Z

[First paper](../../../output/pdf/pass-z-strict.pdf) · [The thirteen exceptions](../../../output/pdf/pass-z-roofs.pdf) · [Proof guide](roofs/README.md) · [AMS-LaTeX](main.tex) · [Generator](run.py) · [Maps](../../../output/z-universal/strict/types.jsonl) · [Counts](../../../output/z-universal/strict/summary.json) · [Catalogue audit](../../../output/z-universal/strict/comparison.json)

The alphabet is T, A, Z, P, with at least one Z. A free vertex lies on no pentagon. An apex is a vertex with five acute angles. We consider the strict inequality `p + u < 12` for the counts of pentagons and apices.

| Class | Generated maps | Status of this independent derivation |
|---|---:|---|
| No pentagon | 10 | Exhaustive direct census |
| At least one pentagon, all free vertices apices | 27 | Exhaustive by the cap argument and the 533 test |
| At least one pentagon and a free nonapex | 13 | Exhaustive by the [thirteen-exception theorem](roofs/README.md) |
| Total | **50** | Up to reflection |

The second class includes the case with no free vertices. The third splits into ten roofs, one triangular frustum and two pentagonal joins. The earlier [direct searches](PROBE.md) for low pentagon counts provide a separate check. The new proof proceeds from the local links and the sphere of normals.

## Reproduce

Run from the project root with Python 3.10, python-flint, SymPy, z3-solver and C and C++17 compilers. The driver compiles the project copy of plantri in a temporary directory. It reads no saved maps.

```sh
python3.10 research/z_universal/strict/run.py
```

A local rerun including the five new numerical checks took 24.7 seconds. The [optional audit](audit.py) loads the old catalogue, recomputes the two counts on each map and compares complete angle-labelled sphere maps up to reflection. The fifty generated maps agreed one for one.

```sh
python3.10 research/z_universal/strict/audit.py
```

Both commands accept `--output DIRECTORY` to use another result directory. By default the output is in `output/z-universal/strict`. To run just the pentagon constructions, use `python3.10 research/z_universal/strict/construct.py --output output/z-universal/strict`.

## Structure of the proof

1. The [trivalent tests](frustum.tex) exclude 556 and 536 at any pentagon count. A 533 corner forces a pentagonal frustum.
2. When all free vertices are apices, the [high-fold argument](high.tex) shows that pentagons with a 5333 or 553 corner have only those corners. The [interval check](check_high.py) uses the previous [frame matrices](../forced/cycles.py). The proof cites the local estimates in [the eight-pentagon paper](../forced/README.md).
3. The [normal fan argument](caps.tex) restores a five-triangle cap on each such pentagon at the level of directions. It applies the [four-source reduction](../no_h/README.md) before the final metric decision. [Construction code](construct.py) uses the [equality routines](../openings/README.md) to generate 23 marked parents, including the fully augmented icosidodecahedron. The program tests lengths after removing the selected caps. Exactly 30 of 42 maps pass. Four have no trapezoid, leaving 24 single removals and two double removals. Two of the 24 would be lost by imposing positive lengths on the capped map.
4. The [pentagon-free proof guide](pure/README.md) describes the 899 marked maps, the 31 passing positive lengths and the ten positive decisions after full fold matching.
5. The [roof construction](roof.tex) proves existence on four related bases. The two double removals already counted in step 3 are also among the thirteen constructions in that section. The two pentagonal joins in [the last section](end.tex) complete the list of fifty. The [companion proof](roofs/main.tex) supplies the converse.

Each line of `types.jsonl` gives a map in the same face-cycle convention as the equality generator. The pentagon constructions include their source, selected sites and removed centers where applicable. The flag `lift_positive` reports the length test on the map with caps restored, before any roof or frustum is added. For the pure cases each row includes positive lengths and a dihedral certificate. The [comparison file](../../../output/z-universal/strict/comparison.json) gives the previous identifier for each one-based output line.

Rebuild the paper from the project root with Tectonic.

```sh
mkdir -p tmp/z-universal/strict
tectonic --outdir tmp/z-universal/strict research/z_universal/strict/main.tex
cp tmp/z-universal/strict/main.pdf output/pdf/pass-z-strict.pdf
```
