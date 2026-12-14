# Blind lattice cores with at most three extra vertices

Let $p$ be the number of original pentagons and $N$ the order of a simple lattice triangulation with twelve pairwise nonadjacent degree-five vertices and all other vertices of degree six. Write $k=N-57-p$. This truncation enumerates marked representations on such cores. A PP may have representations at larger orders.

The fresh run on `parquet-compute-01` generated 411,507 triangulations of orders 68 through 72. Both pentagon regimes are excluded at $k=0,1,2$. At $k=3$, the eleven-pentagon regime is excluded and the twelve-pentagon regime leaves one unpaired template for further testing. The [partial receipt](../../../../output/pp57-blind/lattice/coverage/truncation-receipt.json) records this stage before the remaining quadrilaterals are chosen or certified.

| Number of pentagons | Extra vertices | Outcome |
|---|---:|---|
| 11 | 0–3 | No core with the required original pentagon-corner coverage |
| 12 | 0–2 | No core with the required original pentagon-corner coverage |
| 12 | 3, all unit pentagon caps | One marked core and 27 long-edge layouts. All their trapezoids are paired along their long bases. The independent [paired-base proof](../../../../output/pp57-blind/paired-branch.json) excludes them. |
| 12 | 3, one enlarged pentagon cap | Sixty markings form one orbit on a single triangulation. Two trapezoid long bases meet the enlarged pentagon. Seventy unit triangular cells remain, with 76 neighboring pairs eligible for examination as quadrilaterals. |

The integer side vector of a pentagon cap has positive entries $l_i$ and $h_i=l_{i+2}+l_{i+3}-l_i>0$ cyclically. The boundary has $B=\sum_i l_i$ lattice segments and the cap contains $U=\sum_i l_ih_i$ unit triangles. It uses $(U+B)/2-5$ extra vertices beyond its apex and five original corners, by the Euler formula for a triangulated disk. Since $B-5\le k$, a finite check of the side vectors at $k\le3$ leaves the unit cap and the cap with cyclic sides $1,1,2,1,2$, up to reversal and rotation. The latter uses one additional interior vertex and two boundary midpoints. A second enlarged cap would require at least one further interior vertex distinct from these three.

The nine triangles of an enlarged cap are exactly the two stars of its five-valent apex and its other, six-valent interior vertex. Their eleven triangle incidences overlap in two triangles. Thus the interior vertices are adjacent and the two common neighbors of that directed edge are the boundary midpoints. The scan tries every such apex and neighbor and, for eleven pentagons, every possible remaining degree-five tip. The 55 ordinary pentagon corners in that regime are distinct. In the twelve-pentagon regime 54 vertices are singly covered and three are doubly covered. The surviving raw markings and cyclic adjacency lists are saved in `survivors.jsonl`.

For a survivor, every longer side follows straight grid edges through the extra vertices. The coarsening enumerates returning walks with all permitted corner angles, collects the triangles they bound, and covers every remaining cell incident to an extra vertex. The possible nonpentagonal regions with unit sides are an equilateral triangle or two triangles joined into a rhombus whose original marking can be A or R. A Z requires a longer base. The independent audit checks the shared endpoints of every longer edge, recomputes all layouts and the automorphism orbit, rebuilds the remaining template, and checks the paired-branch evidence hashes.

## Reproduction

With a stock Buckygen executable at `$BUCKYGEN`, conduct the initial stream in an empty output directory as follows. Set `src` to this source directory. Generator output is streamed directly into the filter.

```sh
c++ -O3 -std=c++17 "$src/coverage.cpp" -o coverage
"$BUCKYGEN" -uIhS68 72 >/dev/null 2>generator-only.log
set -o pipefail
"$BUCKYGEN" -IhS68 72 2>generator.log | ./coverage survivors.jsonl >counts.tsv
python3 "$src/orbits.py" survivors.jsonl >orbits.jsonl
python3 "$src/coarsen.py" survivors.jsonl layouts.json
python3 "$src/template.py" survivors.jsonl enlarged-template.json
```

To replay the deposited evidence from the project root, run

```sh
python3 research/pp57_blind/lattice/coverage/check_truncation.py output/pp57-blind/lattice/coverage
```

The stream and both stages of marking use the independently derived lattice reduction. The input contains no prior enumeration of parquet polyhedra.
