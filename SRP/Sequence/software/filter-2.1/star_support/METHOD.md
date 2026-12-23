# Shared unsigned star network

Each edge carries the dot product of the unit rays flanking it in the cyclic
star at an endpoint. This number agrees at its other endpoint. The two vectors
can there be written in the frames of the same incident faces. Their
longitudinal projections both change sign, and their transverse projections
have the same lengths and mutual angle. Degree-three stars prescribe this
dot exactly. At degree four the flanking rays at opposite ports are the same
pair, so the corresponding variables are identified.

The default test uses 128, 256 and 512 equal closed intervals in $[-1,1]$.
For a four-star, prescribing the dot $x$ of the first and third rays gives
planar projections of the second and fourth rays and two possible signs for
their normal components. The table retains the union of those two enclosures,
and also checks the inverse relation with the two axes exchanged. A singular
denominator retains the entire output domain. Strict cofactor signs can
exclude cells forcing overlap of two opposite face sectors. When the
neighboring corner angles repeat in pairs, the two missing rays have equal
projections. Distinctness selects their reflected placement and gives the
kite constraints in `relations.hpp`. For a positive-defect alternating
four-star, properness similarly enforces
$(1+x)(1+y)=(\cos\alpha+\cos\beta)^2$.

For a five-star, take four consecutive rays $A,B,C,D$ in turn. Write
$a=A\cdot B$, $b=B\cdot C$, $c=C\cdot D$, $x=A\cdot C$, $y=B\cdot D$.
The $B,C$ Gram minor is nonsingular. For $z=A\cdot D$ the two possible
signs give
$$
(1-b^2)z=ay+xc-b(ac+xy)
  \;\pm\sqrt{\det G(A,B,C)\det G(B,C,D)}.
$$
All five such ternary constraints act on the same network. The corner
cosines for face sizes 3 through 11 come from the standard rigorous angle
library. Every table operation rounds outward at $2^{-52}$ precision with
128-bit integer products. Square roots use a floating estimate followed by
exact integer correction at both endpoints. The program constructs only
angle relations actually used on the current input. Compressed tables may
be reused across maps in one process.

Constraints on the same variable use the same bin, including when several
arguments of one relation are identified. Propagation removes bins without
any local support. Domains split into exhaustive halves or all singleton
alternatives. A budget return always retains the branch. The final FE stage gives each search 128, 512 and 1,024 nodes respectively. A winning
search supplies the grid, branch count and hash of the exact finite instance.
The solver also accepts rigorously derived domains from panel placements
and linear constraints from the regular-face chord identities. The latter
are generated afresh, with additional equation elimination from 256 bins on.
Failure to find a contradiction in the finite relaxation leaves the map open.

The star-fragment interface applies precisely these local necessary conditions
to a collection of complete cyclic stars. Each unglued exterior edge receives
a distinct dummy endpoint. It adds no missing face cycles, affine equations or
panel domains. The certificate binds the finite instance and the labelled
star description.

All tables depend on the sector sizes and grid resolution. The search
reads no external maps, decisions or precomputed relation tables.
