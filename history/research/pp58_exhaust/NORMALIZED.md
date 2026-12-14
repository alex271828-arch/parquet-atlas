# The paired-trapezoid branch at 58 vertices

The residual Z frontier admits four long-base pair words in this stratum. Each member sees only triangles and pentagons apart from its mate. Each pair therefore uses six distinct original boundary vertices, disjoint from those of every other pair. There are at most nine pairs.

The initial shared-edge angular table excludes squares. In the separated-contact table each of the six possible pentagon rows touching a square contains both exceptional points. Two distinct such pentagons would meet in those same two points and would share an edge by convexity, contrary to separation. At most one pentagon can touch any square. Each of the square's four vertices has a pentagon owner, which would force that one pentagon to contain all four vertices of the square. Thus this table, too, excludes squares.

Set every long common base to length two and every other side to length one. Split each unit rhombus into two equilateral triangles. Replace every long-base pair by a ring of six triangles around its midpoint, then triangulate the pentagons with one new center each. This is a simple triangulation of the sphere. Distinct maximal facets intersect in a vertex or a whole original edge; in particular a new rhombus diagonal cannot duplicate any old side or a diagonal of another rhombus. The twelve pentagon centers have degree five and are pairwise nonadjacent. Each original vertex has degree six. Exactly two of them are adjacent to two pentagon centers, the other 56 are adjacent to one each. All remaining vertices are hexagon centers, which are adjacent only to original vertices.

With a stock Buckygen 1.1 binary, run the following from the project root. The first command compiles the checker and the second streams every isolated-pentagon dual fullerene of orders 70 through 79. The generated triangulations stay in the pipe.

```sh
c++ -O3 -std=c++17 research/pp58_exhaust/norm_fullerenes.cpp -o /tmp/pp58-fullerene-check
buckygen -IhS70 79 2> buckygen.log | /tmp/pp58-fullerene-check survivors.pc > counts.txt
```

The columns are the order, the number generated, the number with the prescribed two double vertices, the number also having isolated uncovered vertices, the number also having disjoint hexagon boundaries, and a positive control at order 72. The control recognizes complete single coverage, the 60-vertex snub configuration.

An independent Buckygen plugin tests the same obstruction inside the generator. The local output directory must exist. In a Buckygen source checkout use

```sh
cc -O3 '-DPLUGIN="/absolute/path/to/research/pp58_exhaust/norm_buckygen.h"' buckygen.c -o /tmp/buckygen-58
/tmp/buckygen-58 -IgS70 79 selected.g6 2> filtered.log
```

On `-01` the unfiltered stream contained 2,370,126 triangulations. Twenty-one had the prescribed two double vertices. Every one had neighboring uncovered vertices, so all orders gave zero. The snub control was recovered once. The catalogue and both counting receipts are in `output/pp58-exhaust`. The four paired root words, square-row checks, both enumeration totals and input digests are independently audited by `norm_receipt.py`.
