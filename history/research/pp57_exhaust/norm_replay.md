# Replaying the 57-vertex catalogue, square, and paired-trapezoid checks

Run the Python scripts from the project root. They use the standard library and the existing source under `research/pp59_exhaust` and `research/pp60_exhaust`.

```sh
norm=research/pp57_exhaust
rows=output/pp57-exhaust/rows
python3 "$norm/norm_catalogue.py" "$Z_ARCHIVE" "$METRIC_INPUTS" "$CANDIDATE_SNAPSHOT" > catalogue.json
python3 "$norm/uncovered/square_parity.py" "$rows/empty/angular.gz" "$rows/empty/corona.gz" "$rows/empty/pentagons.gz"
```

The catalogue command uses the same three inputs as the 59-vertex catalogue audit. It checks each indexed reading of every saved 57-vertex candidate against the pinned Z frontier. All 28 saved candidates have positive intrinsic lengths and an excluded Z neighborhood. Each has at least three excluded roots.

The branch with 11 pentagons has two vertices outside all pentagons. The corner angles around each of these two vertices sum to 330 degrees, requiring an odd number of right angles. Every square containing either of these vertices contains them both. The raw angular table gives 36 such square rows. Each contains a single incident square at each of the two vertices and shares exactly one side with another square. All other squares use the one remaining square row and share two sides with squares. Thus the square adjacency graph would have exactly one vertex of odd degree.

In the branch with 12 pentagons the source table eliminates squares. If there are trapezoids and all long bases are paired, the four residual Z words imply that each pair's six rim vertices are disjoint from every other pair's rim. Assign length two to every long base and length one to every other edge. Split each rhombus into equilateral triangles along its short diagonal. Subdivide each paired trapezoid along this triangular grid using its long-base midpoint. Cone every pentagon to a new vertex. Starting from an actual polyhedron gives a simple triangulated sphere. Its 12 degree-five vertices are pairwise nonadjacent. All other vertices have degree six. Exactly three original vertices are adjacent to two pentagon centers, and 54 are adjacent to one. Every other vertex is one of at most nine hexagon centers. Its neighbors are six distinct original vertices. This construction also covers the case with zero trapezoids.

Use Buckygen 1.1 and an empty working directory. The stock executable must support headerless planar-code output. Supply the source directory containing `buckygen.c` and `splay.c` in `BUCKYGEN_SRC`. The optional plugin and the stock stream checker count isolated hexagon centers independently.

```sh
work=$(mktemp -d)
src=$(cd "$norm" && pwd)
c++ -O3 -std=c++17 "$src/norm_fullerenes.cpp" -o "$work/check"
cc -O3 "-DPLUGIN=\"$src/norm_buckygen.h\"" "$BUCKYGEN_SRC/buckygen.c" -o "$work/filter"
buckygen -IhS69 78 2> "$work/stock.log" | "$work/check" "$work/selected.pc" > "$work/counts.txt"
"$work/filter" -IgS69 78 "$work/selected.g6" 2> "$work/plugin.log"
python3 "$src/norm_decorate.py" "$work/selected.pc" "$rows/separated/angular.gz" "$Z_ARCHIVE" > "$work/diameters.json"
python3 "$src/norm_receipt.py" "$work" "$rows"
```

The 1,942,852 generated triangulations yield one core with disjoint candidate hexagon rims. Its three double-coverage points involve three disjoint pairs of pentagon owners. Each hexagon has three choices of long-base diameter. The archive requires that every face meeting a trapezoid other than its mate be a pentagon or a triangle. Consequently the trapezoid neighborhoods are fixed before assigning any optional rhombi elsewhere. The checker tests all 27 choices against the raw Z words in both orientations. On each hexagon, every diameter fails at least one of its two trapezoid neighborhoods.
