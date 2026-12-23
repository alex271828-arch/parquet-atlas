# Geometric pruning during Census growth

A complete corner word at a vertex of a marked regular polygon has the form
`(n, p, *connectors, q)`. Here the incoming and outgoing edges of the marked
$n$-gon meet side faces of sizes $p$ and $q$. The intervening connector faces
are in order around the vertex. Read one word per vertex in cyclic order.
The outgoing side size at a vertex equals the incoming side size at the next.

`geometry.collar.check_collar(words)` tests those words before filling the
complementary disk. When the result has `excluded=True`, retain the words and
the returned certificate. `replay_collar(words, certificate)` checks the
recorded contradiction. Any compatible bin cycle, unresolved interval
division, or branch limit leaves the corresponding possibility available
to Census. A cap on the number of Gram contraction rounds likewise
preserves every state whose impossibility was still undecided.

`geometry.patch.check(faces)` applies the Gram test to coherently oriented
cycles of unit regular faces that are already present in an open or closed
primal patch. Boundary vertices may have one or several incomplete fans.
`geometry.patch.replay(faces, certificate)` repeats the recorded test.
These Python modules use the standard library.

## Soundness of the collar test

Let $N$ be the marked face normal and $t$ the oriented unit tangent to an
edge. Let $b=t\times N$ be its outward in-plane normal. Set
$c_k=\cos(\pi-2\pi/k)$ and $s_k=\sin(\pi-2\pi/k)$. In the side
face of size $p$ the nonbase unit ray at the end of the incoming edge is
$u=-c_p t+s_p(xb+zN)$ with $x^2+z^2=1$. The same pair $(x,z)$ occurs at
both ends of this edge because the regular polygon is invariant under
reflection through its perpendicular bisector plane. The longitudinal
component changes sign under that reflection.

Set $C=\cos(2\pi/n)$ and $S=\sin(2\pi/n)$. Changing frame to the outgoing
edge gives the components of $u$ in the orthonormal basis $(t',b',N)$ as

$$
 U=-c_pC-s_p xS,\qquad V=s_p xC-c_p S,\qquad H=s_p z.
$$

The nonbase ray from the outgoing side face has components
$v=(c_q,s_q y,s_q w)$, with $y^2+w^2=1$.
At degree three these two rays coincide. At degree four a connector of
size $r$ gives $u\mathbin{\cdot}v=c_r$. At degree five two connectors of
sizes $r,s$ give an intermediate unit ray $h$. Its dot products with $u,v$
are $c_r,c_s$. The projections perpendicular to $h$ have lengths $s_r,s_s$.
Cauchy–Schwarz gives

$$
 c_r c_s-s_r s_s \ \le\ u\mathbin{\cdot}v\ \le\ c_r c_s+s_r s_s.
$$

These conditions permit both signs of the fold, tangencies and coplanar
positions. They hold for all properly embedded regular-faced surfaces,
including nonconvex surfaces and surfaces with a boundary-only kernel.

**Full-circle test.** Each closed quadrant of the phase circle has a
rational parametrization given, up to rotation, by
$(x,z)=((1-t^2)/(1+t^2),2t/(1+t^2))$ for $0\leq t\leq1$.
Partition this interval into equal parts. The first coordinate decreases and
the second increases, so outward rounding of their rational endpoint values
encloses each entire arc. For every pair of incoming and outgoing bins,
`phase.py` retains the transition unless the degree-specific relation above
is impossible throughout the two enclosures. Therefore the phases of an
actual collar lie on a path that returns to its initial bin after exactly
$n$ steps. Empty diagonal of the Boolean transition product proves
impossibility. Overlap, including shared bin endpoints, only adds paths.

**Anchored fold test.** A trivalent corner fixes
$x_0=-(c_q+c_p C)/(s_p S)$. Reflection in the marked plane permits
$z_0=+\sqrt{1-x_0^2}$. At every subsequent trivalent corner $U=c_q$ and
the outgoing state is $(V/s_q,H/s_q)$. At a degree-four corner the
line $A y+B w=D$ cuts the unit circle, with $A=s_q V$, $B=s_q H$,
$D=c_r-c_q U$, and $L=A^2+B^2$. When $L>0$, the two roots take the form

$$
 (y,w)=D(A,B)/L\ \mathbin{\pm}\ \sqrt{L-D^2}\,(-B,A)/L .
$$

The test covers both roots. A strictly negative upper bound for $L-D^2$
excludes the state. If $L$ may vanish, the test returns undecided for that
trace. Reaching a degree-five corner also ends the trace as undecided,
unless all continuations had already failed en route. On a complete circuit
the initial and returned states must overlap. Reversing the circuit and
choosing another anchor preserve necessity.

## Soundness of the patch Gram test

For any known incident unit rays $e_i$ at a vertex, their Gram matrix
has diagonal one, positive semidefinite principal minors and rank at most
three. A known regular face pins the corresponding entry to $c_k$.
For three rays, if two have known scalar products $a,b$ with the third,
their mutual scalar product lies in
$ab\pm\sqrt{(1-a^2)(1-b^2)}$. A negative three-by-three determinant
upper bound is impossible. A four-by-four Gram determinant must contain
zero. All triples and quadruples of observed rays participate, including
those in stars of degree five.

When two regular faces share an edge, perpendicular-bisector reflection
at that edge carries each face's adjacent ray at one endpoint to its adjacent
ray at the other. The dot product of the two rays is therefore shared by
the two endpoint constraints. The code applies this identity only when
both incident faces are present. Unknown corners at boundary vertices have
free initial dot products in $[-1,1]$. For a collar alone, only the base
vertices participate, and each off-base ray receives its own auxiliary
endpoint at that base vertex. Forgetting additional coincidences enlarges
the feasible set. All contradictions found this way persist under filling.

All interval endpoints are integers in units of $2^{-52}$.
Multiplication, division and square root round lower bounds down and
upper bounds up. Exact rational enclosures from Machin's identity and
the cosine series supply polygon angles, with closed-form bounds for
the common small sizes. Cached entries are deterministic and immutable.

## Source and replay checks

The interval arithmetic and Gram contractor are adapted from the project's
`srp_candidates_v1_10_injective_seed/gram_filter.py` (SHA-256
`a5733015c7c70bfbce20f59c9bcd28fe92d5333dd7bf1ec823a903b8491b5839`).
`angle_intervals.py` is the original file from that release (SHA-256
`32f5fe29fc86ed47726d2da66b960a6f48332954e49850a5bb36d801e93512c9`).
The anchored recurrence follows the marked-decagon
`srp-10-gon/filtering/corona.py` (SHA-256
`a3e1bd884a2c0e5adef333e8430cb9c5f1e89b4c10d510fa38f8cf8632f87ac3`).
The full-circle rational-bin test includes the degree-five connector bound.

Run `python -B -m unittest tests.test_geometry` in the package root to
exercise regular prism and antiprism collars, an icosahedral star, two
types of exclusion certificates, and an open patch with its subpatches.
The worker regenerates every exclusion from the current word list. It
replays the resulting certificate before committing that decision.
