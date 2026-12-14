# Catalogue-free spherical links at 57 vertices

These programs take the five cyclic angle words as their only geometric input. All angle words below are in degrees. They enumerate necessary local configurations and face populations. They do not certify a convex realization.

## Defining the search

The five input words are (60,60,60), (90,90,90,90), five times 108, (60,120,60,120), and (60,60,120,120). In each angular star the angle sum is strictly less than 360. At zero, one, two, or three pentagons the least positive defects are 30, 12, 24, and 36. The total excess over 57 ordinary defects of 12 degrees is 36. A triple would require three separate double-pentagon neighbors. The three remaining regimes therefore have either two uncovered vertices, three alternating point contacts, or a common pentagon side and one alternating contact.

For a selected face corner with angle a, choose side rays e=(1,0,0) and u=(cos(a),sin(a),0). Let b and c be the exterior fan sectors immediately bordering these two sides, and let L and R be their exterior dihedral angles. The next exterior rays are

```
x = (cos(b), -sin(b) cos(L), -sin(b) sin(L))
y = cos(c) u + sin(c) cos(R) (-sin(a),cos(a),0) - (0,0,sin(c) sin(R)).
```

At degree three these rays coincide. At degree four their scalar product equals the cosine of the middle sector. At degree five the spherical triangle inequality bounds their separation between the absolute difference and sum of the two middle sectors. All two-sector sums used by the implementation are at most 180 degrees. Convexity also places e,x,y,u in cyclic order, giving two necessary nonnegative oriented triple products. With python-flint Arb at 128 bits each fold is enclosed in a closed grid cell. A pair of cells is removed only upon a strict interval contradiction. A cyclic face must admit one consistent choice of a cell on each of its sides. A trivalent spherical cosine-law calculation checks the coordinate signs directly.

## Commands

Run the programs in an isolated directory containing these sources. Supply Python with python-flint, NumPy and SciPy, and a C++17 compiler. No project archive, classification data, or previous run is read.

```sh
python3 blind_links.py --cells 128 --out grid128
python3 population_bounds.py grid128 populations128
c++ -O3 -std=c++17 face_support.cpp -o face_support
mkdir -p all64
for m in separated mixed empty; do
  python3 blind_complex.py 64 "$m" "all64/$m.grammar"
  ./face_support "all64/$m.grammar" "all64/$m.survivors"
done
python3 hinge_balance.py all64 grid128 populations128 aggregate3 --radius 3
```

The angular station at each face corner starts with its own angle, followed by the angle across the outgoing edge. Matching a pair (s,t) across their side identifies the reverse observation as (rotate(t,-1),rotate(s,+1)). The full-face test alternates support for a closed dihedral cycle and support on the opposite facet. Tables use complete cyclic angle stars. Distinct facet types with a common corner angle may still agree at this stage.

A separate uncovered-square proof is required for `--empty-pair`. The independent source is `../uncovered/square_hinges.cpp`. It forces the two uncovered vertices onto one side of their unique common square. Convexity makes every other face containing both vertices share that same side and border the square there. To apply only the definition-based grammar, use `all64/empty.grammar` throughout.

```sh
mkdir -p cover64 crease16
python3 blind_complex.py 64 empty cover64/empty.grammar --empty-pair
./face_support cover64/empty.grammar cover64/empty.survivors
for m in separated mixed empty; do
  dir=all64
  if [ "$m" = empty ]; then dir=cover64; fi
  ./face_support "$dir/$m.grammar" "crease16/$m.survivors" 16
done
python3 hinge_balance.py crease16 grid128 aggregate3 crease16-cuts --radius 1
python3 hull_cuts.py crease16 grid128 crease16-cuts hull16
```

A colored row marks each side whose fold cell starts at or above 45 degrees. At the threshold both neighboring closed cells are available. The multiplier certificates enforce equal occurrence counts for every hinge and its reverse including its color. When a row is read with its first vertex at a different corner, the color bits rotate with its sides.

## Certificates

Every candidate sphere contributes a nonnegative integer multiplicity to each permitted face row. Its equations include edge balance, Euler's identity, the pentagon count, and the prescribed counts of exceptional vertices. The weight in the uncovered count is 60 divided by the degree. Summing it over all incident faces gives 60 at each uncovered vertex. For any integral population objective c, the optimizer suggests multipliers y and a denominator d. Exact integer comparisons establish A-transpose times y at least d times c on every column. Thus the integer optimum is bounded above by the floor of (b dot y)/d. The validator rebuilds the columns and repeats all comparisons with Python integers.

```sh
python3 audit_duals.py all64/mixed.survivors grid128/mixed-rings.txt \
  populations128/mixed.tsv aggregate3/mixed-certs.json aggregate3/mixed.tsv mixed
```

The lower-dimensional hull in `hull_cuts.py` only chooses additional integral directions to test. Each exclusion still requires the exact multiplier certificate above. Local or linear feasibility is a necessary condition for any complete body.

## The rectangular strip through the uncovered edge

Take the unoriented direction of the compulsory edge connecting the two uncovered vertices. A proper vertex is incident with at most one edge in this direction. At a pentagon or triangle a marked side is unique. A rectangle or rhombus that has a marked side has the opposite side marked too. A trapezoid can have both bases or a single leg marked. An oriented direction distinguishes the two ends of every marked edge.

If a facet contains a marked side, its plane contains this direction. A parallel edge incident with any of its vertices then belongs to the facet. If a facet contains an off-facet marked edge at one of its vertices, its other such edges must point into the same open side of the support plane and have the same direction sign. Two facets with marked sides cannot share an unmarked edge, since their distinct planes intersect along the marked direction.

Orthogonal projection along the direction sends every parallel edge to a distinct vertex of the silhouette polygon. The exterior dihedral at that edge equals the turning angle there. Their sum is at most 360 degrees. The lowest permitted closed fold cell gives a lower bound on each term, computed within the same blind hinge grammar before marking directions. Both incident faces count each physical edge once, which yields a budget of 256 when one cell is 180/64 degrees.

```sh
c++ -std=c++17 -O3 zone.cpp -o zone
mkdir -p zone64
./zone cover64/empty.survivors zone64/empty.rows
python3 zone_balance.py zone64/empty.rows cover64/empty.survivors.hinges \
  grid128/empty-rings.txt hull16/empty.tsv zone64/bounds
python3 audit_zone.py zone64/empty.rows cover64/empty.survivors.hinges \
  grid128/empty-rings.txt hull16/empty.tsv zone64/bounds
python3 rectangle_contacts.py zone64/bounds/empty.tsv zone64/final
```

The two-page AMS source `rectangle_lemma.tex` proves that the rectangle contacts require at least seven rectangles. Its finite combinatorial step is independently replayed in `rectangle_contacts.py`.
