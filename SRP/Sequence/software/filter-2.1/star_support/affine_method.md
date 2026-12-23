# Affine chord constraints in the star network

The input is a closed oriented map of unit regular faces and the variable
numbering of the shared-star solver. For every edge UV let e = V − U.
Let a and b be unit rays from U towards the other adjacent corners on the
two incident faces. The network variable is x = a·b. Reflection in the
perpendicular bisector plane carries both rays to the corresponding two
rays at V. The edge variable is therefore the same from either endpoint.

In an incident n-gon, each corner P has the form P = U + A e + B a.
Write t = 2 cos(2π/n). The first two edge vectors have oblique coordinates
(1,0) and (t,1). Later edges satisfy E[j+1] = t E[j] − E[j−1].
Because e·a = −t/2, the squared chord from U to P is
A² + B² − t A B. If Q on the incident m-gon has oblique coefficients
(C,D) relative to e and b, put u = 2 cos(2π/m). Expanding the squared
distance gives the affine expression

    |P−Q|² = |P−U|² + |Q−U|² − 2AC + u AD + t BC − 2BD x.

Consequently two face pairs describing the same vertex distance give a
linear equation between their edge variables. A second source of equations
is available around *every* regular face with at least four corners. For
successive vertices P0,…,P3, the edge recurrence gives
P3−P0 = (1+t)(P2−P1). All vertices are equidistant from the circumcenter.
Expanding their squared distances from any fixed vertex Y therefore gives
d3−d0 = (1+t)(d2−d1), with dj = |Pj−Y|². Two passes propagate sparse
affine distance expressions. The stronger setting also eliminates unmeasured
distances from these identities by fraction-free row operations. Limits on
expression sizes or on output coefficients discard consequences and leave
the affected candidate available.

Coefficient arithmetic is exact in an integral power basis. The nonrational
generators and their reductions follow from the equations for roots of
unity (write z+1/z = 2 cos(2π/n)). Phi satisfies x²−x−1 = 0 and sqrt(2)
satisfies x²−2 = 0. The three other generators are 2 cos(2π/n), with
polynomials x³+x²−2x−1, x³−3x+1 and x⁵+x⁴−4x³−3x²+3x+1 for
n=7,9,11 respectively. Polygon geometry specifies each root. Their outward
dyadic bounds use the project's certified rational cosine evaluation. Any
relation implied by the specified reductions holds at these roots. The
construction needs no irreducibility or degree assumption about a composite
coefficient field.

Only the interface to the integer-bin solver rounds coefficients, each
outward in units of 2^-20. An excluded bin must fail the linear equation
for every value in its interval and every allowed value of the other
variables. The equations use all possible folds and require no convexity
or visibility-kernel restriction.

The local star model supplies relation indices. The quick and final grids share
the sparse distance expressions derived from the input face cycles and
their exact edge-variable numbering. The worker retains only one such map. No classification
or exclusion list enters the equations.
