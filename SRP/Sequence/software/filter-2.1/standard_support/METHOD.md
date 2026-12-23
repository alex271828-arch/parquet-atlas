# Standard filtering in Filter 2.1

F reads the oriented face cycles. Each test is a necessary condition for an
embedded sphere with regular unit faces, proper intersections and a nonempty
closed visibility kernel. Tests may run in any permutation. The first
certified contradiction excludes the map. A branch limit, arithmetic failure
or ambiguous interval gives no exclusion.

## Local Gram constraints

The variables are dot products of unit rays from a vertex. A prescribed face
of size `p` gives the exact angle `π − 2π/p`. Across an edge, the two
neighbouring rays have the same dot product at both ends. Reflection in the
perpendicular bisector plane of that edge transports each side face to
itself. This equality holds for concave, convex and coplanar joins.

For the three dot products `x, y, z` of three rays, the determinant is
`1 + 2xyz − x² − y² − z²`. It is nonnegative. Holding two entries fixed
also places the third between `xy ± √((1−x²)(1−y²))`. The implementation
keeps the full interval between the two bounds. Every four-ray principal
determinant must contain zero because the ambient dimension is three. The
contractor does at most 32 rounds, intersecting the domains of equal
variables and visiting all three- and four-ray subsets at every vertex.

The C++17 contractor in `gram.cpp` uses the same outward integer arithmetic
and exact visit order as `local_gram.py`. Both use endpoints scaled by
2^52. Products use signed 128-bit intermediates. Variables stay in the unit
interval around zero, and even the four-ray determinant's unsimplified
termwise absolute bound is at most 24. A floating-point square root merely
suggests an integer. Two exact multiplication comparisons settle the
ceiling. A label outside the native byte representation or an unsupported
fan returns control to Python. Helpers are compiled once under a cross-
process lock with a cache key covering the source, platform and compiler
command. No map-level decisions are shared between runs.

## Coupled folds

The two bin resolutions are 256 and 1,024. At a four-valent star the
opposite-ray dot products obey a quadratic equation. Both solutions enter
the table. When the denominator interval contains zero the whole row
remains possible. Strict Gram-cofactor signs exclude combinations forcing
an intersection of nonadjacent sectors. The two resolutions own separate
tables. Each connected component receives 4,096 search nodes. An exact
renumbering, its domains, and the identities of immutable relation tables
form the key for the process-local component cache. It clears at 10,000
entries. The relations stay live while cached, so their object identities
remain unique. Degree-five stars also participate in the local Gram test.

## Global constraints and placement

The affine and squared-chord equations follow from the actual polygon
sizes. Linear and positive-semidefinite solvers propose certificates whose
integer weights and regular-polygon constants are verified with outward
bounds. A strict gap is necessary. Similarly the metric/rank route verifies
each proposed principal-minor witness. Its greedy cliques and bounded
subset choices can miss an obstruction. The stages reuse a vectorized,
bounded basis and face-block cache. Solver failures and nonfinite proposal
coefficients cannot establish contradictions. These routes never compare
a numerical residual to a tolerance to reject a candidate directly.

Interval trilateration starts from a largest face or from a rigid trihedral
star. Each seed receives 2,048 branch nodes. The constructor retains both
sides of each sphere lift. The trihedral seed's initial sign fixes global
reflection only. A seed can exclude only after its entire placement domain
has been contradicted. The placement tests use enforced distances, affine
relations, injectivity and strict intersection predicates. The star test
must refute both global orientations by strictly infeasible closed
half-spaces. Zero margin is compatible with a closed kernel. An embedded
coplanar seam is permitted.

## Distance arithmetic

A trihedral seed may reuse another seed's verified squared-distance bounds
for exactly the same labelled map. The proof of a bound uses only affine
face equations, prescribed chords and graph-distance bounds from the
origin. Each seed begins with its own list of active distances and inserts a
cached value only when it would have computed that value.

For larger maps, `distance.cpp` accumulates one triangle of the symmetric
residual matrix, counting off-diagonal terms twice in the error bound.
Dyadic endpoints have magnitude below 2^75 and the fast path accepts
coefficient magnitudes up to 2^52. These bounds ensure the signed products
fit in 128 bits. The kernel checks the remaining sums, negations and error
products for overflow. Python handles the final outward division and
recomputes the whole bound with arbitrary precision on any failed check.
