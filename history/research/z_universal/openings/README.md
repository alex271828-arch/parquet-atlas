# Pass Z by inverse contraction

[Five-page proof](../../../output/pdf/pass-z-equality-enumeration.pdf) · [AMS-LaTeX](proof.tex) · [Standalone program](../../../output/z-universal/openings/pass_z_equality.py) · [Counts](../../../output/z-universal/openings/summary.json) · [Maps](../../../output/z-universal/openings/types.jsonl)

Write `p` for the number of pentagons and `u` for the number of vertices at which five 60° angles meet. This program enumerates the entire branch `p + u = 12`, including rectangles, up to reflection. It uses the [four-source theorem](../no_h/README.md). The theorem gives the contraction of any body in this branch. The program inverts that contraction, starting with four explicit unit solids. It reads no data files. The case `p + u < 12` remains a separate problem.

## Run

Use Python 3.10 or later with `python-flint` installed. The recorded run used Python 3.10 and python-flint 0.9.0. Copy the standalone file anywhere or use the following command from the project root.

```sh
python3.10 output/z-universal/openings/pass_z_equality.py --workers 6 --cross-check --output output/z-universal/replay-equality
```

Omit `--cross-check` for the shorter run. Add `--p 12` to restrict the search to the four unaugmented sources. Any integer from 1 to 12 works. An obtuse corner of a trapezoid must be on a pentagon at equality, so zero pentagons is impossible. The default output directory is `pass-z-equality`. Each completed run replaces the two result files in its output directory.

## How to check the search

1. [Sources and parents](sources.py) generate the twelve pentagonal sites on each solid and reduce allowed subsets by the full symmetry group. Each selected pentagon takes a unit pyramid. Coplanar triangles merge, and each resulting facet is checked by exact arithmetic.
2. [Local openings](links.py) enumerate splits of a vertex. Each new edge has two incident faces, each obtained by cutting a triangle or inserting a quadrilateral. Test the angles and the side of each supporting plane. [Propagation](grow.py) matches both ends of each inserted face and allows at most one cut per triangle. [Symmetries](orbits.py) identify equivalent sets of cuts and insertions.
3. [Lengths](lengths.py) eliminate the signed changes of old edge lengths once for each parent. Each component of new edges has one positive length variable. Exact integer checks verify either a positive solution or a separating row. With `--cross-check`, [direct.py](direct.py) repeats every decision by assembling the equations on the expanded faces. The two calculations share the final rational feasibility routine.
4. [Canonical traversal](canon.py) compares the entire angle-labelled sphere in both orientations. [The driver](enumerate_z.py) counts each distinct type once across all parents.

## Recorded results

| Unit source | Parents | Parents yielding types | Opening orbits with Z | Types | With rectangles |
|---|---:|---:|---:|---:|---:|
| Dodecahedron | 5 | 3 | 8 | 8 | 0 |
| Icosidodecahedron | 81 | 81 | 2,785 | 687 | 57 |
| Pentagonal orthobirotunda J34 | 83 | 82 | 12,005 | 4,518 | 57 |
| Gyroelongated pentagonal birotunda J48 | 3 | 2 | 731 | 3 | 0 |
| **Total** | **172** | **168** | **15,529** | **5,216** | **114** |

There were 320,277 compatible labelled assignments, of which 320,241 contain Z. After symmetry reduction the two length tests agreed on all 15,529 orbits. They accepted 5,216, all distinct. On six local workers the [short run](../../../output/z-universal/openings/summary-fast.json) took 4.13 seconds and the [double calculation](../../../output/z-universal/openings/summary.json) took 8.88 seconds. The map files were byte-identical.

The dodecahedron with sites (0,6) or (0,7,9) and J48 with sites (0,6) have no compatible opening with Z. J34 with sites (0,6) has seven opening orbits with Z. All seven fail positivity.

## Read a result

Each line of `types.jsonl` is one JSON object.

- `source`, `sites`, `p` identify the source, the selected pentagons numbered from zero in that model, and the number of surviving pentagons.
- `faces` contains pairs of equally long arrays. The first is the oriented vertex cycle and the second gives the label at each vertex. Labels 3, 4, 5, 6 mean 60°, 90°, 108°, 120°. Vertex numbers need not be consecutive.
- `cuts` lists the parent triangle index and vertex of each cut. In `strips`, an entry [i, j, Z] puts the long side on the parent facet traversing the edge from i to j. For R the endpoints are sorted. These indices refer to the augmented parent before splitting.
- `components` groups split parent vertices that share one new edge length. For each component the next two integers a, b of `positive_pairs` specify the positive increment a + b(√5 − 1)/2. These are witnesses for the projected equations. Old edge changes can be recovered by solving the parent equations. A sufficiently small common multiplier then gives an opening.

`summary.json` records the counts by parent, source, operation and pentagon count. The operation `unchanged` means that the pyramid attachments already produced a Z and no vertex needed splitting.

## Optional comparison and rebuild

Only [compare.py](compare.py) reads the previous catalogue. It audits sphere incidence, angle words and vertex defects, recomputes p and u and compares exact canonical maps. To check a restricted run add the same `--p` option to this command.

```sh
python3.10 research/z_universal/openings/compare.py output/z-universal/replay-equality/types.jsonl
```

The [twelve-pentagon control](../../../output/z-universal/openings/comparison-12.json) matched all 494 types. The [full comparison](../../../output/z-universal/openings/comparison.json) matched all 5,216, with no differences or duplicate maps in either list.

Rebuild the standalone Python file and the paper from the project root with the following commands.

```sh
python3.10 research/z_universal/openings/package.py
mkdir -p tmp/z-universal/openings
tectonic --outdir tmp/z-universal/openings research/z_universal/openings/proof.tex
cp tmp/z-universal/openings/proof.pdf output/pdf/pass-z-equality-enumeration.pdf
```
