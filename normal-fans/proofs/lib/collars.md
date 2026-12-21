# Exceptional collars and the four caps

This note supplies two parts of the covering argument in §3 of
[the article](https://github.com/alex271828-arch/parquet-atlas/blob/main/normal-fans/paper/paper.pdf). We first show why a search starting at an
exceptional facet is finite and why five of its collars can be settled by
a cut. We then prove that the sections in the large-facet lemma admit
just four covering fans. A covering fan may have coarsenings obtained by
letting some edges shrink to zero. Maximality is decided later, in §4.

## What a collar determines

A letter $j$ denotes a plane angle $\alpha_j=\pi-2\pi/j$ and a sector
$2\pi/j$ on the normal sphere. As in §1, put $x=12$ and $y=30$.
Mark a facet whose word is nonconstant and contains $x$ or $y$.
Its **collar** consists of the chambers incident with its normal.
The walls from the marked node are the **radial walls**. The other
walls of the collar form its rim.

At each letter $f$ of the mark, read the chamber as $(f,a,\ldots,b)$,
from the incoming side of the marked facet to its outgoing side.
If the next chamber reads $(g,c,\ldots,d)$, the letters $b,c$ must be
consecutive in the word of the panel sharing that side. Also, the two
chambers must give the same length $\ell$ to their common radial wall.

### The spherical link

Intersect the solid with a small sphere about a vertex and rescale
to the unit sphere. The link has sides $\alpha_i$ and angles equal
to the interior dihedrals. A wall of length $\ell$ gives a dihedral
with cosine $\xi=-\cos\ell$. Strict convexity and positive defect give

$$
2\max_i\alpha_i<\sum_i\alpha_i<2\pi.
$$

There are three to five sides. For a triangle the cosine between
sectors $i,j$ opposite $k$ is

$$
d(i,j;k)=
\frac{\cos\alpha_k-\cos\alpha_i\cos\alpha_j}
     {\sin\alpha_i\sin\alpha_j}.
$$

One angle determines a quadrilateral with given sides. Two consecutive
angles determine a pentagon. In either case all but one of the unit
vectors to the link vertices are then known. The last vector has
prescribed scalar products with its two neighbours. The two circles on
the sphere give at most two choices, and convexity fixes the side of
the diagonal. In particular all ordered triples of vertices in cyclic
order must have determinants of the same strict sign.

For a quadrilateral there is also a useful interval test. Write
$a,b,c,d$ for its successive side lengths and $h$ for the diagonal
across $a,b$. If $\xi$ is the cosine at their common end, then

$$
z=\cos h=\cos a\cos b+\sin a\sin b\,\xi.
$$

The two triangles must be strict, so $|\xi|<1$ and
$|z-\cos c\cos d|<\sin c\sin d$. At the common end of $a,d$ the two
angles must sum to less than $\pi$. Equivalently their cosines have
positive sum. Multiplication by $\sin h$ gives

$$
\frac{\cos b-z\cos a}{\sin a}+
\frac{\cos c-z\cos d}{\sin d}>0.
$$

Interchanging $a,b$ and $c,d$ gives the inequality at the other end.
All these conditions are linear in $\xi$, so the admissible set is an
open interval, possibly empty.

Adjacent angles vary in opposite senses. To see this, fix two adjacent
unit vectors $u,v$ in the cyclic list $u,w,z,v$. Vary the angles at
$u,v$ by rotating $w,z$ about $u,v$ respectively. The partial derivatives
of $w\cdot z$ with respect to those angles are, up to a common sign,
$\det(u,w,z)$ and $\det(w,z,v)$. Their signs agree by strict convexity.
Keeping the side $wz$ fixed therefore makes the angles vary oppositely.
This allows the use of endpoint bounds when transferring an interval
from one wall to the next.

### Why no letter above 60 occurs in the collar

If $j>60$, the other angles of its link sum to within $6^\circ$ of
$180^\circ$. For two other angles, $3,5$ falls short and $3,7$ and
$4,5$ overshoot. For three, even $3,3,4$ overshoots. Thus only
$(3,6,j)$, $(4,4,j)$ and $(3,3,3,j)$ are possible.

Put $c=\cos(2\pi/j)$. The dihedral cosine between two letters other
than $j$ in the first two cases is $(1-4c)/3$ and $-c$, respectively.
In the last case the diagonal across two consecutive threes has
cosine $(1+3\xi)/4$. At the end where the two sides of the link
both have label $3$, the angle-sum test gives

$$
\frac{1+3\xi}{4}<\frac12-c,
\qquad\text{hence}\qquad \xi<\frac{1-4c}{3}.
$$

Since $c>\cos(\pi/30)$, in all three cases the cosine between
the two smaller letters is **less than $-0.99$**.

Now consider a corner of the marked facet with letter $f=12$ or $30$.
The link inequalities give the following complete lists of the
*other* letters, up to reversal.

| $f$ | Two other letters | Three other letters |
| --- | --- | --- |
| $12$ | $(3,k)$ for $5\le k\le11$, $(4,4)$, $(4,5)$ | $(3,3,3)$ |
| $30$ | $(3,6)$, $(3,7)$, $(4,4)$ | $(3,3,3)$ |

Substitution in $d(f,a;b)$ in both orders gives $|\xi|<0.95$ on both
radial walls for triangles. The largest absolute value is
$|d(12,3;11)|<0.943$. For the quadrilateral the diagonal test gives
$|\xi|<\tan(\pi/f)/\sqrt3$. Thus neither radial wall can have the
cosine forced above.

There are just two places for a putative $j>60$.

* **Opposite the mark.** This requires $(3,3,3,j)$ with a marked $3$.
  In each of the sixteen words, a marked $3$ has a neighbour $12$
  or $30$. The intervening radial wall would have to satisfy both
  incompatible bounds.
* **Next to the mark.** The panel with letter $j$ has a constant word
  by §1, so $j$ occurs at both ends of its common side with the mark.
  Both marked letters belong to $\{3,4,6\}$. The only adjacent pairs
  of these in the sixteen words are $44$ and $66$, flanked by $12$
  or $30$. At either end the *other* radial wall lies between two
  smaller letters, giving the same contradiction.

This argument is local. We have yet to bound the letters that might
first appear when the complementary disc is filled.

## The finite collar search

The three groups of marks in the table are taken in order, with
$K=66x44x$. A fan is covered in the first group for which it has a
mark. Earlier groups can therefore be excluded from all node words
on that pass. All constant words are allowed, subject to the local
bounds just proved.

| Mark | Words | Cyclic lists | Surviving collars | Distinct completed maps |
| --- | ---: | ---: | ---: | ---: |
| Contains $30$ | 5 | 31,069 | 12 | 51 |
| Contains $12$, apart from $K$, with no $30$ | 10 | 9,464 | 21 | 38 |
| $K$ | 1 | 929 | 7 | 40 |
| Total | 16 | 41,462 | 40 | 129 |

Here are the geometric conditions behind the computation in
[`mixed.py`](../mixed.py). Cyclic lists are taken up to symmetries
of the mark, reversing each chamber reading on reflection. A radial
wall gets one shared interval for its dihedral cosine. Intersect the
restrictions at the two ends and propagate through quadrilaterals
in both directions. From the resulting links obtain intervals for
the cosines along the rim.

At a rim node complete the partial cyclic word in all possible ways.
If just one sector remains, the two incident exposed walls belong
to the same new chamber. Consecutive such choices prescribe a chain
of sides and angles in a single link. When at most $\pi$ of perimeter
remains, at most two sides can be added, since the total perimeter is
strictly less than $2\pi$. Test one side by the distance between the
ends of the chain and two sides by the two-circle construction.
Two added sides can have labels only in $\{3,4,5\}$. For a single
side a possible label above $60$ is retained as one symbol with
unrestricted cosines, adjacent only to itself in a node word.
Longer gaps may be left open. Discard a choice only when it has
no compatible continuation on one side or the other.

All interval bounds are rounded outwards. Bisection may apply the
same necessary tests to an open arc before testing the whole collar.
In particular, for two consecutive pentagons one can first restrict
a cosine on the opposite arc and then the cosine shared by the
pentagons. The substitution $\xi=2t^2-1$, $0\le t\le1$, covers its
whole range. A failed test must exclude the entire interval under
consideration. A narrow interval alone never proves impossibility
or rigidity.

The forty survivors each contain a triangle and otherwise only
triangles and quadrilaterals. Starting at the triangle and following
the radial walls now determines the metric exactly.

## Why five collars admit a parallel cut

In five collars the marked word contains only $6$ and $12$. At a $12$
the other letters are $36$ or $63$. At a $6$ they are $333$, and the
two dihedrals along the marked sides agree.

Put the marked plane at the bottom. Move it a little upwards,
stopping below every vertex off the plane, including vertices of fixed
tile dissections. Each old side gives a parallel side of the new section.
At a $12$ the two neighbouring panels still meet, so the turn is
unchanged. At a $6$ the two panels are separated by a third one
touching the mark only at the vertex. Reflection in the vertical
bisector interchanges the two rising rays. Indeed the base rays are
interchanged, the dihedrals agree, and each rising ray makes an angle
of $60^\circ$ with the corresponding base ray. Their intersections
with the new plane are therefore at equal distances from the old
vertex. The inserted side divides the old $60^\circ$ turn into two
$30^\circ$ turns. The new facet has word $C_{12}$.

We must also check the dissections of all altered panels.

* In a panel sharing a side with the mark, a tile meeting that side
  in a segment has just one side translated. It remains equiangular.
* A tile touching that side at a single point is an equilateral
  triangle. At an interior point two other tiles cover the side on
  either hand, leaving at most $60^\circ$. At an endpoint another
  tile covers the side and the panel angle is at most $120^\circ$.
  In either case all the incident tile angles are $60^\circ$.
  The line of the cut is therefore parallel to the opposite side
  of the triangle.
* In the middle panel at a $6$ a single tile occupies its entire
  $60^\circ$ corner. It too is an equilateral triangle, and the
  equal distances just proved give the same parallel cut.

Each clipped triangle is a $3366$ trapezoid. Removing small
equilateral tips from its acute corners leaves an equiangular hexagon.
Thus the new polyhedron is parquet. Its fan keeps all old nodes and
adds a diagonal in each quadrilateral chamber at a marked $6$.
All other chambers are unchanged. Each cut strictly reduces the
number of quadrilateral chambers, so repeated cuts terminate.

## Completing the other collars

Use the disc argument of §4. Across a chosen exposed side the chamber
is either new or already present. In the latter case pair the two
exposed occurrences in reverse order. The two intervening walks bound
separate discs. This remains valid when a new chamber touches the
old region elsewhere, since the further identifications can be made
later.

For an attachment choose a wall with $\xi>-0.99$. A first letter
above $60$ cannot occur at either endpoint, whose node word already
contains a smaller letter. If it occurred elsewhere in the new
chamber, the wall would be between two smaller letters and would
have $\xi<-0.99$. This proves the bound as the search advances.
One exposed side fixes a triangle or quadrilateral for each possible
reading. For a pentagon we also require that the new chamber use up
the last sector at one endpoint. This forces its next side to coincide
with the neighbouring exposed side, giving the second known length.
If some reading still leaves a free pentagon, try another exposed
side. The computation checks that a suitable side exists or that
the boundary is impossible.
In the one case requiring an additional test, exactly two sectors
are missing at a node. Their common wall has one unknown cosine.
Bisect its entire interval and test the two adjacent links and their
neighbours as on the rim. No subinterval survives.

There are $151$ closures and $129$ distinct labelled maps, counting
reflections only once. In decreasing order of chamber count, compare
each map with the retained larger maps and the prisms of orders $12$
and $30$. The straight paths of §4 certify $126$ strict refinements.
If a source is realizable, its lengths transported along the paths
give equilibrium at the old nodes by preservation of the sectors
and at intermediate nodes by straightness. This comparison therefore
requires a realization only of the target.

### The three positive constructions

The three remaining maps have exact spherical links. The chambers
glue with matching sides, and the sectors sum to $2\pi$ at each node.
Developing the resulting spherical metric gives a local isometry
from a sphere to the unit sphere, hence a one-sheeted covering.
The [positive integral length witnesses](models/witnesses.json)
satisfy the equilibrium equations of §2. To check closure for a word
whose letters have least common multiple $l$, start with one direction
and add $l/j$ steps at each turn $j$. Write the directions as powers
of a primitive $l$th root of unity. Closure is precisely divisibility
of the length-weighted polynomial by the $l$th cyclotomic polynomial.

The table gives the prescribed lengths of the sides *following*
the successive letters of each exceptional facet.

| Chambers | Exceptional word | Following lengths |
| ---: | --- | --- |
| 26 | $5y66y^2 66y$ | $(3,1,2,1,3,1,2,1,3)$ |
| 24 | $(66x^2)^2$ | $(2,1,1,1)^2$ |
| 24 | $66x44x$ | $(2,1,1,3,1,1)$ |

The first polygon is a regular pentagon of side three with trapezoids
on two nonadjacent sides. The other two are $3\times1$ rectangles
with trapezoids on both long sides or just one. Each attached trapezoid
has bases three and two and unit legs. Every remaining mixed facet
has only $60^\circ$ and $120^\circ$ corners, so the equilateral cuts
above suffice. These are parquet realizations outside the four
infinite series.

## The four caps above a large facet

We now assume there is **no exceptional facet** and that the fan
lies outside the four infinite series. Thus the only mixed words are
$3366$, $3636$ and $36666$. By the large-facet lemma in §3 the possible
constant words $C_n$ have

$$
n\in\{3,4,5,6,8,10,12,16,20\}.
$$

For the last three orders put $m=n/2$. The section $S$ is an
equiangular $m$-gon made of original edges. Below it lies a one-cut
antiprism with lower facet $F$ of order $n$. Above it lies the cap,
in which every vertex of $S$ is trivalent. The exterior pairs along
$S$ alternate between $3k$ and $k3$ for a fixed $k=4$ or $5$.

### Which pairs can be glued?

The panels of the cap on $S$ alternate between equiangular $k$-gons
and either equilateral triangles $T$ or trapezoids $Z=3366$ with
long bases on $S$. Indeed a $k$ occurs only on $C_k$, and only
$T,Z$ have two consecutive $60^\circ$ corners.

The upper dihedrals along the seam have cosines $d(m,3;k)$ and
$d(m,k;3)$. The lower one has cosine $-d(n,6;3)=-\tan(\pi/n)/\sqrt3$
by parallelism of $F$ and $S$. The two angles on each seam edge
must sum to less than $\pi$. This is equivalent to

$$
\min\{d(m,3;k),d(m,k;3)\}>\frac{\tan(\pi/n)}{\sqrt3}.
$$

For clarity the table gives the two sides of the test rounded to
three decimals. The comparisons follow by substitution in the
cosine formula.

| $n$ | Right side | Left side at $k=4$ | Left side at $k=5$ |
| ---: | ---: | ---: | ---: |
| 12 | 0.155 | 0.333 | −0.079 |
| 16 | 0.115 | 0.577 | 0.073 |
| 20 | 0.091 | 0.795 | 0.188 |

These inequalities also suffice for the gluing. A lower one-cut
antiprism fits any such $S$. For sufficiently small $a>0$ shorten
each side by $a/2$ at both ends, translate it outwards in the
section plane by $(a/2)\tan(\pi/n)$ and downwards by
$(a/2)\sqrt{3-\tan^2(\pi/n)}$. Each joining leg has length $a$.
Between two consecutive shortened sides the gap has length

$$
a\bigl(\cos(2\pi/n)+\tan(\pi/n)\sin(2\pi/n)\bigr)=a.
$$

These gaps supply the intervening equilateral triangles. To see
convexity, join a point in each piece by a segment. In orthogonal
projection on a plane perpendicular to any seam edge, the two
panel half-planes, one above and one below the seam, form a convex
angle by the seam test. The segment therefore crosses the section
plane on the inner side of this edge. This holds for every edge,
so the crossing belongs to $S$. Each half of the segment now lies
in its own convex piece.

### Rectangular panels

For $k=4$ all the edges rising from $S$ have one length $l$, by
equality of the two legs in each panel. The seam links give a common
inclination. The upper rectangle edges are horizontal, joined by the
short bases of the trapezoids. Regard a triangle as having a short
base of length zero.

At a triangle apex the known angles $90^\circ,60^\circ,90^\circ$
leave strictly less than $120^\circ$ for further sectors. At an end
of a positive short base the known angles $90^\circ,120^\circ$
leave strictly less than $150^\circ$. A split there would require
two $60^\circ$ sectors. They cannot span the gap $\alpha_m\ge120^\circ$
by the strict triangle inequality in the link. Thus at each vertex
one sector joins the two horizontal rays, so one facet closes the
whole rim.

For existence take regular $S$ and small $l>0$. Move each side
carrying a rectangle horizontally inwards by
$q=l/(2\sin(2\pi/m))$ and upwards by $\sqrt{l^2-q^2}$. The intervening
sides shorten by $2q\sin(2\pi/m)=l$. All upper sides are positive and
the top is equiangular. This gives one fan for each $m=6,8,10$.

Conversely, if a short base vanishes in a given realization, increase
all side lengths of $S$ by a common small amount, leaving the legs
of both bands unchanged. The extra vectors close, since they form a
regular $m$-gon. Each vanished short base reappears. In the limit the
corresponding weights go to zero, proving the asserted coarsening
by §2.

### Pentagonal panels

Only $(n,k)=(20,5)$ remains. We first construct a reference cap and
then identify every possible completion by its edge directions.

**The reference cap.** Orient a regular icosahedron with two vertices
at the poles and the two rings of five vertices at heights $r,-r$
about the centre. Truncate the edges at their thirds and keep the
part at heights at least $r/3$. In units of the new edge, $S$ has
alternating lengths $1,2$. The lower edge of each upper ring pentagon
has length one. Each hexagon coming from a triangle with two upper
and one lower ring vertices is bisected along a horizontal diagonal
of length two, leaving a trapezoid $Z$. Above this first band lie
five whole hexagons and the polar pentagon. The lower band fits by
the seam test.

**The facets above the first band.** In any completion index the
successive pentagons $P_i$ around $S$ modulo five. Let $U_i$ be the
vertex of $P_i$ opposite its side on $S$. Between $P_i$ and $P_{i+1}$
lies a $T$ or $Z$. Denote the upper ends of its two rising edges by
$B_i,C_i$, coincident for $T$. The next pentagon edges go from $B_i$
to $U_i$ and from $C_i$ to $U_{i+1}$.

These directions agree with the reference cap because the seam links
fix the panel planes and all face turns are prescribed. For $Z$, at
either end of its short base the known angles $108^\circ,120^\circ$
leave strictly less than $132^\circ$. The gap is $120^\circ$, as in
the reference hexagon. Two sectors of $60^\circ$ cannot span it in a
strictly convex link. For $T$ the known angles
$108^\circ,60^\circ,108^\circ$ leave strictly less than $84^\circ$.
The gap is now $60^\circ$, the angle between the two ascending rays
from the ends of the lower side of a regular hexagon when their
origins are brought together.

In either case a single facet $M_i$ in the plane direction of the
reference hexagon contains the chain $U_i,B_i,C_i,U_{i+1}$, omitting
a repetition. Since it has a $60^\circ$ or $120^\circ$ corner, the
allowed words imply that all its angles are of these two sizes.

**The shared edges.** At $U_i$ consider the next edges of $M_{i-1}$
and $M_i$ beyond the two edges of $P_i$. A $120^\circ$ corner gives
the upward direction $a_i$ of the common edge of the corresponding
reference hexagons. A $60^\circ$ corner gives a horizontal direction
parallel to the lower side of its hexagon. A mixed pair is impossible.
An upward edge lies in both supporting planes through $U_i$, hence
in both facets by convexity. Either the two facets share that edge
or both continue horizontally.

Let $Q_i$ be the upper end of the shared edge, or $U_i$ if that edge
is absent. The remaining boundary of $M_i$ joins $Q_i$ to $Q_{i+1}$
by a horizontal edge, possibly of length zero. Indeed, measure
directions in its own plane with the lower side at $0^\circ$.
The two sloping sides bordering it have directions $60^\circ$ and
$300^\circ$ on a cyclic tour. Between them only
$120^\circ,180^\circ,240^\circ$ are available, the first and last
for the optional shared edges. These directions still apply if
the lower side has vanished.
All $Q_i$ therefore have the same height.

**Closing the top.** If all $Q_i$ coincide, the five facets close at
one vertex. Their sectors already contribute at least $300^\circ$,
so no pentagon corner can occur there. Otherwise the positive
horizontal edges form a convex polygon in the five directed positions
of a regular pentagon. At least three edges are positive because no
two positions are opposite. Two of the positive positions must be
consecutive.

At their common vertex $Q_i$ there are two cases.

* If $Q_i\ne U_i$, both incident $M$ sectors are $120^\circ$.
  Only one further sector fits. The plane through its horizontal
  rays is supporting.
* If $Q_i=U_i$, the known sectors total $228^\circ$. Either one
  sector joins the horizontal rays or two $60^\circ$ sectors
  intervene. In the latter case their separating unit vector has
  scalar product $1/2$ with each horizontal ray. There are just
  two solutions, $a_i$ and its reflection in the horizontal plane.
  The first lies in both $M$ planes and would be their shared
  edge, contrary to $Q_i=U_i$. The second points down. All edges
  at the vertex are then horizontal or descending, so the horizontal
  plane is again supporting.

Consequently the polygon is a facet. Omitting any one of the five
directions would create a turn of at least $144^\circ$, leaving a
plane angle of at most $36^\circ$. That is impossible for a parquet
facet. Thus all five upper edges survive whenever the top is not a
single point.

**Refinement.** The only possible losses from the reference cap
are short bases of the lower trapezoids, shared upward edges, and
possibly the whole top pentagon. Give each missing edge of the
reference map weight zero. In a hexagon the two exterior turns at a
lost side merge to $60^\circ+60^\circ=120^\circ$. The collapsed top
contributes zero closure. Thus the original lengths satisfy the
equilibrium equations on the reference map. Adding any small positive
multiple of the reference lengths restores its full fan.

## How the two arguments fit together

The first four constructions of §3 already cover fans outside the
four infinite series that admit a refinement in one of them. Otherwise
every refinement stays outside the four infinite series by transitivity.
An exceptional facet therefore leads either to one of the three
realized fans above or to a parallel cut. If cuts are needed, the
last leaves a $C_{12}$ facet. If none is needed and the original fan
is not small, it already has a constant word outside the nine words
of §3. In both cases the large-facet lemma applies once the exceptional
facets are gone. The four caps give the last four covering fans.
