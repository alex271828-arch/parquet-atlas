# Eight-site inverse pilot at 40 vertices

The inputs are the five marked angular polygons and fresh, uncolored planar triangulations. At the eight-site endpoint of the contraction described in this investigation, eight disjoint pentagons contain all forty original vertices. In this pilot every exterior face is a quadrilateral. Euler gives 26 such faces.

After contracting the pentagons, an exterior face meets two, three or four distinct pentagon sites. At each site it contains either one corner or the two endpoints of a pentagon side. A two-site quadrilateral spans a pentagon side at both sites. Such digons lie in ordered strips between sites of the reduced map. A three-site quadrilateral spans a pentagon side at exactly one site, and a four-site quadrilateral spans none. Every site must ultimately account for all five of its pentagon sides.

Generate all eight-site loopless triangulated plane maps with connectivity at least two, using their actual labeled edge rotations. For the initial inverse step, two adjacent triangles may be merged to a quadrilateral only when their union has four distinct vertices. The program counts all pairwise disjoint such merges per host by their number.

For the detailed pilot keep the branch in which the reduced host has only triangular faces. Each of its 12 faces chooses one of three sites to span a pentagon side. Each edge can carry a nonnegative number of digons. Those choices must supply exactly five side occurrences at each site; they automatically require fourteen digons. For the host H the number is the coefficient of the product of all eight site variables to the fifth power in the polynomial product of one linear form per face and one geometric series per edge. The face linear form is the sum of its three site variables and the edge series has ratio the product of its two site variables. Truncating each variable past the fifth power makes this an exact finite recurrence.

The assignments count choices on the generator's indexed host. They retain its site and edge labels and may include invalid intersections, star defects and unrealizable metrics. No classification total follows from this intermediate count.

```sh
c++ -std=c++17 -O3 research/pp40_blind/restore_rims.cpp -o /tmp/pp40-restore-rims
plantri -c2m2T 8 | /tmp/pp40-restore-rims > output/pp40-blind/restored-rims.json
python3 research/pp40_blind/check_bipyramid_count.py output/pp40-blind/restored-rims.json
python3 research/pp40_blind/expand_bipyramid.py output/pp40-blind/expanded-bipyramid.json
python3 research/pp40_blind/check_lengths.py output/pp40-blind/expanded-bipyramid.json output/pp40-blind/expanded-bipyramid-exclusion.json
```

The independent hexagonal-bipyramid count uses a transfer around the six equatorial sites. The expansion control restores distinct original vertices at each pentagon rim, glues the quadrilaterals, and checks directed edge pairing, three-connectivity, proper face intersections and marked corner capacities. Its selected marking fails exact positive-length feasibility by a chain of forced edge equalities. The failure applies only to that marking.

## Full inverse count on the eight-site endpoint

Allowing all exterior face arities modifies each unmatched true triangle's factor to $1+x_i+x_j+x_k$. The constant represents an original triangular face without a spanned side. A strip of digons has series $1/(1-x_i-x_j-x_ix_j)$. Its three letters represent a triangle spanning one of the two sites, or a quadrilateral spanning both. A diagonal removed to make a true quadrangular host face cancels the strip factor on that diagonal. The disjoint-merge recurrence includes each permitted choice of these diagonals. The exact truncated polynomial computation gives 10,090,658,039,215,810,712,133,319,379 indexed marked-triangulation assignments before the face-angle and geometric tests. A single description can occur on several auxiliary triangulations.

```sh
c++ -std=c++17 -O3 research/pp40_blind/all_rims.cpp -lgmpxx -lgmp -o /tmp/pp40-all-rims
plantri -c2m2T 8 | /tmp/pp40-all-rims > output/pp40-blind/all-rims.json
```

## Four-valent angular obstruction in the shortest unpaired layouts

In a quadrilateral spherical link, splitting along a diagonal expresses each of its two adjacent endpoint angles as the sum of two spherical-triangle angles. Three cosine-law evaluations propagate bounds on a dihedral angle to a neighboring edge. Opposite edges constrain the same spherical diagonal. All endpoints use the same dihedral for each spatial edge. The program bounds trigonometric constants using rational alternating Taylor bounds and rounds subsequent intervals outwards. The two exposed subtriangles of a potential A face may share a straight angle in its vertex link, so each exclusion covers that merger as well.

```sh
python3 research/pp40_blind/short_lattice/adjacent_folds.py output/pp40-blind/short-lattice
```

The 52 input layouts all fail. Fourteen fail before propagation, 35 in the first sweep, and three in the second. Each failure records the conflicting intervals and the generating constraint in `adjacent-folds.json`.

## Exact edge-length system

`hinge_lengths.decide(faces)` solves the positive edge-length equations for T, R, A, Z and the general equiangular P. It returns either edge lengths in the basis $1,t$ with $t=(√5-1)/2$ or a rational dual row combination proving infeasibility. The latter combination produces a nonzero vector of nonnegative coefficients for a linear combination that would have to vanish on a strictly positive solution. The public function `verify` replays either witness using rational arithmetic.

## Blind hinge recovery and exact certificates

`hinge_symmetry.marked_orbits` enumerates automorphisms by lifting a marked root-face flag and tests both orientations. All marked automorphisms preserve the hinge solution by its uniqueness on any fixed positive length vector. After these edge identifications, the two rectangular controls have two affine hinge coordinates each. The triangular-belt control has six. The generic bounded Z3 calls returned unknown on these maps.

The alternative discovery procedure reads only the cyclic marked faces. It proposes a point by numerical solution of the Gram rank equations, refines it at 640 decimal places, and uses integer relations to propose polynomial roots. Every original vertex constraint and positive length equation must then verify exactly. A failed numerical search returns unresolved. The three 40-vertex controls pass on the first generic start, including the example with twenty degree-five vertices.

```sh
c++ -O3 -std=c++17 research/pp40_blind/verify_angular_dag.cpp -lflint -lgmp -o /tmp/pp40-verify
python3 research/pp40_blind/recognize_hinges.py output/pp40-blind 0 --checker /tmp/pp40-verify
/tmp/pp40-verify < output/pp40-blind/symmetric-hinges/core-52-4d477b505f01.dag
```

Indices 1 and 2 run the rectangular controls. For a user-supplied marked map, replace the corpus index by `--input faces.json`. The discovery step uses NumPy, SciPy, mpmath, python-flint, and z3-solver. The C++ replay uses FLINT. On Homebrew, add `-I/opt/homebrew/include -L/opt/homebrew/lib` when needed.
