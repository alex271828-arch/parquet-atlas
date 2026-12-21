# Geometry of the sixty chamber words

This note supplies the geometric arguments used by [maximal.py](../maximal.py) in the search of [the paper](https://github.com/alex271828-arch/parquet-atlas/blob/main/normal-fans/paper/paper.pdf), §§2 and 4. It addresses two questions. Which partial spherical maps can be discarded without losing a maximal fan? What proves that a completed map does or does not give a fan?

A fan is ordered by refinement, allowing spherical isometries of either orientation. The four infinite series are removed before taking maximal elements. We use the covering proposition of §3 of the paper in the following form. Apart from eleven separately tested constructions, every maximal fan is small and admits no proper parquet refinement, even if the four infinite series are restored. This **unrestricted maximality** justifies all the local refinements below. We impose none of these maximality tests on the eleven constructions.

A small fan has only the following cyclic words about its nodes, up to reversal.

$$
C_3,\ C_4,\ C_5,\ C_6,\ C_8,\ C_{10},\ 3366,\ 3636,\ 36666 .
$$

Here $C_j$ consists of $j$ copies of $j$. A letter $j$ denotes a spherical sector of angle $2\pi/j$ and a plane angle $\alpha_j=\pi-2\pi/j$ in the corresponding facet. We put $10$ in parentheses in a concatenated word. A node represents a facet. A chamber represents a vertex. In particular a $C_5$ node and a pentagonal chamber play different roles.

## Links and their wall lengths

The **link** at a vertex is the intersection of the cone pointing into the solid with the unit sphere about the vertex. It is polar to the chamber of outward normals. For a chamber word $j_0,\ldots,j_{m-1}$ let the unit vertices of the link be $v_i$, with the side from $v_i$ to $v_{i+1}$ of length $\alpha_{j_i}$. Read indices modulo $m$. Put $c_i=\cos\alpha_{j_i}$, $s_i=\sin\alpha_{j_i}$ and let $z_i$ be the cosine of the spherical wall length from chamber corner $i$ to corner $i+1$. The link angle at $v_{i+1}$ has cosine $-z_i$. Thus

$$
v_i\cdot v_{i+1}=c_i,\qquad
v_i\cdot v_{i+2}=c_i c_{i+1}-s_i s_{i+1}z_i .
$$

For $m\le5$ these equations specify the entire Gram matrix once the wall cosines are known. In a triangle the second scalar product is $c_{i+2}$.

A **strict system** on a labelled cell decomposition of the sphere assigns a single value $-1<z_e<1$ to each wall, used on both sides. It supplies unit vectors as above for each link with $[i,j,k]=\det(v_i,v_j,v_k)>0$ for every cyclically ordered triple. Different links may use different frames. The sectors at each node must sum to $2\pi$.

Such a system gives a tiling of the unit sphere. Indeed, the vector $\sum_i v_i\times v_{i+1}$ has positive scalar product with every $v_j$. Central projection from this hemisphere gives a convex polygon since all the other vertices lie strictly to the left of each directed side. Take the spherical polars and glue them along equal walls. There is no angular defect at a node. Development across walls is therefore consistent locally and, by simple connectivity, globally. The resulting local isometry from a compact sphere onto the unit sphere is a covering, hence an isometry.

### A comparison allowing zero walls

A **weak system** allows $-1<z_e\le1$ and nonnegative cyclic determinants. Every four vertices of each link must span three dimensions. A wall with $z_e=1$ has length zero.

**Sign lemma.** Compare a strict link with a weak link of the same three to five side lengths in the same order. Either all corresponding wall cosines agree or their differences have at least four cyclic changes of sign, ignoring zeros.

**Proof.** The assertion for triangles follows from the scalar products above. For any four vertices in cyclic order let $G,H$ be the Gram matrices of their strict and weak realizations and put $D=G-H$. The alternating signed minors of the four column vectors give a kernel vector $k$ of $G$ with strictly alternating signs. For $H$ we obtain a nonzero kernel vector $l$ with the same signs, allowing zeros. Positive semidefiniteness gives

$$
k^{\mathsf T}Dk\le0,\qquad l^{\mathsf T}Dl\ge0 .
$$

The entries $(-1)^{a+b}D_{ab}$, numbered in the order of those four vertices, either all vanish or include both signs. If all are nonnegative the first inequality forces them to vanish. If all are nonpositive the second is an equality. Then $l$ belongs to the kernel of $G$ and is proportional to $k$, giving the same conclusion.

In a quadrilateral only the two diagonal scalar products can change. They must change in opposite senses. Each determines two opposite wall cosines, so the signs alternate.

In a pentagon let $\delta_i$ be the change in $v_{i-1}\cdot v_{i+1}$ from the weak to the strict link. Its sign is opposite to the change in $z_{i-1}$. Applying the test to four consecutive vertices gives

$$
\delta_j,\quad \delta_{j+1},\quad -\delta_{j+3}
\quad\text{all zero or of both signs, for every }j .
$$

Two zeros in any triple force the third. Zeros at $0,1$ force a zero at $3$, then at $4,2$. Zeros at $0,2$ force a zero at $4$, giving consecutive zeros again. If only $\delta_0=0$, the signs at $1,3$ agree, as do those at $2,4$, and the signs at $2,3$ differ. This gives four changes. With no zeros, two runs of opposite signs would have lengths two and three or one and four. Apply the test to the pair in the run of two or the middle pair in the run of four. The third entry with its minus sign would have the same sign as the pair.

It remains to exclude five equal signs. Put

$$
A_i=[i,i+1,i+2],\qquad B_i=[i,i+1,i+3].
$$

For either realization the following identities hold.

$$
A_i^2=s_i^2s_{i+1}^2(1-z_i^2),\qquad
B_i B_{i+1}=A_{i+4}A_{i+1}+B_{i+3}A_i .
$$

The first follows by expanding the Gram determinant. For the second, project the other four vectors onto the plane perpendicular to $v_{i+1}$ and use the planar determinant identity $[a,c][b,d]=[a,b][c,d]+[a,d][b,c]$, where the two-entry brackets are oriented areas. Thus positivity of every $A_i$ implies positivity of every $B_i$. A vanishing determinant in the weak link forces some $z_i=1$, making the corresponding diagonal scalar product strictly smaller than in the strict link.

Consequently the realization with the larger diagonal scalar products has strictly positive cyclic determinants. Take it first in the subtraction, so now all $\delta_i>0$, and use its $A_i,B_i$. On four vertices starting at $i$ its kernel vector is $(A_{i+1},-B_{i+2},B_i,-A_i)$. The first quadratic inequality gives

$$
A_{i+1}A_i\delta_{i+4}\ge
A_{i+1}B_i\delta_{i+1}+B_{i+2}A_i\delta_{i+2}.
$$

Dropping the last positive term and multiplying over $i$ gives $\prod_i A_i>\prod_i B_i$. Multiplication of the determinant identities for $B_iB_{i+1}$ gives the reverse inequality. This proves the lemma.

**Global consequence.** On the dual graph mark the sign of each changed wall cosine, delete unchanged edges and take one connected component with an edge. The graph is simple since two convex chambers in the strict tiling meet along at most one side. Every vertex of the component contributes at least four sign changes. Each facial walk has length $m\ge3$ by simplicity and the degree bound and contributes at most $2m-4$ changes. Indeed a triangle contributes at most two, and $m\le2m-4$ for $m\ge4$. Counting the same changes at vertices and around faces gives

$$
4V\le 4E-4F=4V-8
$$

by Euler's formula. Thus no wall changed. Equal Gram matrices determine congruent chambers, and matching one chamber determines the rest. In particular a weak system with a vanishing wall disproves the existence of a strict system on that map.

### Passing a length through a chamber

Write $C(j)=\cos\alpha_j$ and $S(j)=\sin\alpha_j$ when the argument is a letter rather than a position. In a quadrilateral beginning with letters $i,j,k,l$, a prescribed first wall cosine $z$ determines the diagonal cosine $g=C(i)C(j)-S(i)S(j)z$. The two triangles on this diagonal determine the link. Besides $|z|<1$, the exact conditions are

$$
\begin{aligned}
|g-C(k)C(l)|&<S(k)S(l),\\
\frac{C(i)-g C(j)}{S(j)}+\frac{C(l)-g C(k)}{S(k)}&>0,\\
\frac{C(j)-g C(i)}{S(i)}+\frac{C(k)-g C(l)}{S(l)}&>0 .
\end{aligned}
$$

The first condition makes the second triangle strict. Each sum on the left is the sum of the cosines of the two angles at one diagonal end multiplied by the sine of the diagonal length. Positivity says their angles sum to less than $\pi$. These are linear tests in $z$, so the domain is an interval. The adjacent wall cosine is a continuous strictly decreasing function on it by the sign lemma.

For a pentagon two known walls suffice. If the corresponding chords have a common end, as with $02,24$, they triangulate the pentagon. Otherwise take them to be $02,41$. Place $2,4$ on the same side of $01$, then construct $3$ from its distances to $2,4$. Two dot products fix the projection on the plane of the two known vectors. The unit norm fixes the remaining coordinate up to sign and the cyclic orientation chooses the sign. Check all cyclic determinants. This uses only algebraic operations and square roots.

## Equilibrium and local refinements

A spherical wall length and the length of its dual polyhedral edge are different quantities. On a realized spherical tiling let $w_e$ be the latter length and $t_{pe}$ the unit tangent along wall $e$ directed away from node $p$. The closure equations of the facets, rotated through a right angle, are

$$
\sum_{e\ni p} w_e t_{pe}=0 \quad\text{for every }p.
$$

For completeness, crossing a wall from chamber $U$ to chamber $V$ adds $w_e$ times the unit normal of its great circle pointing into $V$. Around a node the increments sum to zero by equilibrium. Facial cycles generate the cycle space of the dual sphere, so integration from any starting vector gives one vector $a_U$ per chamber. On the cone over $U$ set $h(x)=a_U\cdot x$. Across a wall the pieces agree. For nonnegative weights the slope along a transverse line can only increase. Convexity on generic lines and continuity give convexity everywhere. Thus $h(x)=\max_U a_U\cdot x$ is the support function of the hull of the $a_U$. Its strict bends are exactly the positive walls. When all weights are positive the jumps about two adjacent nodes span their two tangent planes, so the hull is solid.

Every solid obtained this way on the small alphabet is parquet. Constant words already give equiangular faces. In each of $3366,3636,36666$ cut off small equilateral triangles at all acute corners. The new corners are $120^\circ$ and the remainder is an equiangular hexagon.

### The shortest wall at a constant node

Each of the following changes introduces strict convex bends while preserving the old strict bends. Even if the result belongs to one of the four infinite series, this contradicts unrestricted maximality.

At a node $C_m$ with $m\in\{3,4,5,8,10\}$ the greatest incident wall cosine is at least

$$
 h_m=\begin{cases}
 \cot(\pi/m)/\sqrt{3},&m=3,4,5,\\
 \cot(2\pi/m)/\sqrt{3},&m=8,10 .
 \end{cases}
$$

Otherwise mark an interior point of each outgoing wall at distance of cosine $h_m$ from the node. In the second line use alternately $h_m$ and $1/(2\sin(2\pi/m))>h_m$. Join consecutive marks by minor arcs. The cosine law gives triangles $m66$ in the first case and $m46$ in the second. The new nodes are $3366$ or $C_4$. Raise the support value at the centre slightly, fixing its values at the marks and all other old nodes. On each new triangle the increment is linear on the cone and vanishes along the chord. This gives a strict bend there, while the old bends persist by continuity.

### Reflected triangles and the fivefold node

Next suppose two $3mm$ triangles meet along their $mm$ side. They are reflections. Join their two $3$ corners to the midpoint of that side, bisecting each $3$ and giving four right angles at the midpoint. Lower the support value there slightly. In each triangle the new linear pieces meet in a convex bend, as seen by restricting to the old base where its midpoint has been lowered. This excludes the pair. In particular $388$ and $3(10)(10)$ are impossible, since for $m=8,10$ the two link inequalities in §4 of the paper force the same triangle on the other side.

There is one related test at $C_5$. If all five incident words read $5434$ from the node, adjacent chambers are reflections by the quadrilateral construction. Their radial lengths alternate and hence agree. The diagonal from $5$ to $3$ bisects both angles. Draw all five diagonals and slightly lower the support value at the common node. Each diagonal has a strict bend, as one sees at its intersection with the other diagonal. The centre becomes $C_{10}$ and each affected $3$ becomes $66$. This again contradicts maximality.

### Convexity after erasure

When joining chambers we use the following fact. A simple closed curve of great-circle arcs bounding a disc with at least three corners, all of interior angle less than $\pi$, bounds a convex polygon in an open hemisphere on that side.

Fix an interior point $p$. Among interior points $q\ne-p$ consider those for which the shorter arc from $p$ to $q$ lies in the interior. This set contains a neighbourhood of $p$ and is open by compactness of each arc. It is also relatively closed. A limiting arc lies in the closed disc. It cannot pass through a corner of angle less than $\pi$. To touch a side it would have to follow that side up to a corner, also impossible. The interior with at most one point removed is connected. Hence every such arc lies inside. By taking limits the closed disc contains the shorter arc between any two nonantipodal points of it.

If the disc contained antipodes, join them to a corner distinct from both. The two shorter arcs form a semicircle passing through that corner, a contradiction. The cone over the disc is therefore convex and contains no line. The origin lies outside the convex hull of the disc, so a separating plane puts the disc in an open hemisphere.

## Why polar diagonals cannot be short

We prove that a diagonal of a link in the search has length at least $60^\circ$ in a fan maximal even with the four infinite series restored. The pentagon case is strict and does not require maximality.

### The pentagon bound

First consider a pentagon. Each link side is at least $60^\circ$. Fix the lengths and minimize a specified angle in the closure of the convex family. Every limit lies in an open hemisphere. Indeed, the sum of the radii to two points half a perimeter apart has positive dot product with every boundary point, since the distances to the two points sum to less than $\pi$. After central projection a limit cannot be a doubled segment. One of its monotone halves would have at least three original sides, of total length at least $\pi$.

Suppress straight angles. The minimizing corner remains, since its original angle was less than $\pi$. If at least four corners remain, triangulate from its predecessor and vary just the diagonal cutting off the corner. Both signs of variation are possible, even after restoring the suppressed points on their sides. This contradicts minimality. Thus the minimum occurs in a triangle. No three sides could combine into one. Two sides $a,b$ are therefore at least $120^\circ$ and the third satisfies $60^\circ\le c<120^\circ$ by the perimeter bound. The least angle has cosine

$$
 \frac{\cos c-\cos a\cos b}{\sin a\sin b}
 \le\frac{1/2-\cos a\cos b}{\sin a\sin b}\le\frac13 ,
$$

by decreasing monotonicity in $a,b$. Hence on a strict pentagon $z>-1/3$. For adjacent sides $x\ge y$ we have $x+y<180^\circ$, so the span cosine $g=\cos x\cos y-z\sin x\sin y$ satisfies

$$
 g<\cos x\cos y+\tfrac13\sin x\sin y
 \le\cos^2 y+\tfrac13\sin^2 y\le\tfrac12 .
$$

### The quadrilateral bound

In a quadrilateral mark a wall when $g>1/2$. The opposite wall is marked too. There is at most one such pair, since by the triangle inequality through the diagonal intersection the perimeter is less than twice the sum of the diagonals, and is at least $240^\circ$.

The following finite calculation uses all $261$ readings, meaning the $60$ chamber words of §4 of the paper with a distinguished first side and sense of traversal. For each quadrilateral reading intersect its interval of admissible wall cosines with $g>1/2$. For each nonempty intersection try every reading on the other bank in matching endpoint order, allowing $3$ and $6$ to interchange. At each node the two endpoint labels must agree or belong to this pair, by the small alphabet. On the other bank use the triangle value, the open quadrilateral interval or the necessary pentagon inequality $g<1/2$. In this last inequality recompute $g$ for that bank. Each test is linear in one variable with real algebraic coefficients. The outcomes of this finite check are as follows.

1. A marked reading is $iijj$ or $ijij$ with one of $i,j$ equal to $3$ and the other at most $5$.
2. The opposite bank is a quadrilateral with the same two initial letters. For unequal initial letters the whole readings agree.

The initial letters agree, so the mark continues on the other bank. We show how this would give a refinement.

For $iijj$, reflection interchanging the ends of both marked walls preserves the chamber by uniqueness from one wall. Its axis joins the midpoints orthogonally. For $ijij$ with $i\ne j$, a half-turn about the intersection $H$ of the diagonals exchanges the marked walls, by the same uniqueness and equality of their lengths. Let $\pm X$ be the intersection of their supporting great circles. The half-turn exchanges $X,-X$, since an axis through $X$ would preserve each circle. Thus $X\perp H$. The endpoints $A,B$ of a marked wall have positive scalar products with $H$, the midpoint of each diagonal, whereas $A\cdot B=z<0$ by the formula for $g$. In the plane of the wall use axes $X$ and the projection of $H$. The second coordinates have the same sign, so the first have opposite signs. Hence the great circle perpendicular to $X$ cuts both open walls orthogonally.

The perpendiculars agree across each wall, by the midpoint property or by reflection of the whole chamber. They give a complete great circle avoiding the nodes. Add a segment normal to its plane to the polyhedron by Minkowski addition. Its support function adds a strict bend along this circle. Old facets translate and new ones are rectangles by orthogonality. This contradiction proves the bound.

## Why the root choices cover every maximal fan

The plane angles at a small vertex come from $60^\circ,90^\circ,108^\circ,120^\circ,135^\circ,144^\circ$. Each link side is shorter than the path along the others and its perimeter is less than $360^\circ$. The resulting $34$ triangular, $23$ quadrilateral and $3$ pentagonal words have respectively $141,109,11$ readings. We measure spherical area in units of $\pi/180$. The least chamber area is $6$, and the total is $720$. Thus at most $120$ chambers occur.

A root is a distinguished first chamber, or a specified neighbourhood from which to complete the sphere. In any ordered list of possible root words, a sphere can be assigned to the first word it contains. Earlier words can then be omitted. Among equivalent choices of root one may compare neighbouring readings in either orientation. Comparison stops at the first unknown entry, preserving the least complete reading and all ties.

### With no pentagonal chambers

If there is a triangle, one may start at the first triangle present. Only $388$ and $3(10)(10)$ need be omitted by the midpoint argument. Passing through a known wall determines each successive chamber.

If all chambers are quadrilaterals, Euler's formula gives $\sum_v(4-\deg v)=8$. A trivalent node is required, necessarily $C_3$. Consider every compatible triple of incident readings. From any one radius the three adjacent transfers must return to its original cosine. Each transfer is continuous and strictly decreasing on an interval. Consequently their composition has interval domain and at most one fixed point. Intersecting the domains and bisecting encloses the fixed point. An endpoint coincidence used for exclusion can be checked algebraically by reversing the transfers.

### With pentagonal chambers

Let $N_i$ count nodes $C_i$, and $j_i(w)$ be the number of letters $i$ in a chamber word $w$. The spherical excess gives its area

$$
a(w)=360-\sum_i j_i(w)(180-360/i).
$$

First take $558$ as a root **without a bound on** $N_5$. For every other word direct substitution gives

$$
a(w)=12j_5(w)+15j_8(w)+6j_{10}(w)+30q(w),
\qquad q(w)\in\mathbb Z_{\ge 0}.
$$

Since only constant nodes have sectors $5,8,10$, summing over all chambers with multiplicities now gives

$$
720=60N_5+120N_8+60N_{10}+30\sum_w q(w).
$$

Thus in the absence of $558$ we need only $0\le N_5\le12$. A chamber cannot visit a node twice, so $j_5(w)\le N_5$. Reserve enough area for the missing fives and for completing the counts of eights and tens to multiples of eight and ten respectively.

For precision the priority order is as follows.

1. After $558$ take the remaining triangles in decreasing area with lexicographic tie breaking, saving $46(10),468,456,466,566$ for later.
2. Take $3338,333(10),334(10),3348,3454$ and, only if $N_5=12$, take $3445$.
3. Take the five saved triangles in the order displayed, inserting $3438,343(10)$ just before $566$.

All other words remain available. In particular $3445$ stays available when $N_5<12$. The initial unrestricted case, the early triangle and quadrilateral choices and the two inserted quadrilaterals give $439$ root and count choices in all. The searches with and without triangles for each of the thirteen values of $N_5$ may revisit cases already covered.

After the two inserted quadrilateral choices, if $566$ is the only triangle left, neither $8$ nor $10$ occurs in the remaining words. With no triangle to choose as root, take a pentagonal chamber for $N_5=0,12$ and a chamber at a fivefold node for $N_5=1,2$. Otherwise some chamber has $a(w)-12j_5(w)>0$, since the differences sum to $720-60N_5$. It suffices to try every possible first such chamber. This last choice works also for $N_5=10,11$ with $566$ the only triangle, since its difference is zero.

### The equator at twelve fivefold nodes

When $3445$ is chosen as root at $N_5=12$, every chamber has $a(w)=12j_5(w)$. Among the possibilities still present, only $3445$ contains a $4$. At every fourfold node the two $44$ walls are opposite, so they continue round a great circle. Every $44$ wall belongs to this circle since two such circles could not cross at a fourfold node.

In a given hemisphere the endpoints of the perpendiculars away from the circle alternate between $3$ and $5$. Indeed the matching endpoint at a $5$ must also be a $5$, and there is no $6$ in $3445$. Consecutive chambers are reflections by uniqueness from their common perpendicular side. Thus there are an even number $m$ of equal arcs, each of length $2\pi/m$. Since each arc is minor, $m\ge4$. The $m$ chambers on one side use $12m$ units of area, so $m\le30$. Every even value in these bounds is admitted to the test.

Equating the two expressions for the same polar diagonal gives the cosine of the opposite $35$ wall. When $m=10$ this is

$$
\frac{\cos(2\pi/m)-\tfrac12\cos(2\pi/5)}
     {\sin(2\pi/3)\sin(2\pi/5)}
=\frac{\cot(\pi/5)}{\sqrt{3}}.
$$

This is exactly the side length condition for the next division.

## Optional diagonals and the greatest support

A chamber $3p3p$ having a wall of cosine $\cot(\pi/p)/\sqrt{3}$ consists of two reflected $p66$ triangles. Indeed the cosine law gives that value for the two equal legs and the quadrilateral is determined by its angles and one side. When $p=3$ either diagonal works. It is safe to draw the diagonal for the search provided its weight may be zero. The undivided option can be suppressed only after the equality has been established exactly.

In the triangle search without pentagons this applies for $p=3,4,5$. With pentagons the corresponding triangle searches use $p=5$ for $N_5\ge2$, as does the equatorial case at $m=10$. No old triangle disappears. With pentagons the new triangle $566$ is last among the triangles and does not displace an earlier root. Without pentagons root the subdivided drawing at its first triangle. Dividing a $3$ sector into $66$ preserves the permitted node words. It cannot produce a new constant node subject to the shortest wall test or a new star of five $5434$ chambers. In the searches with pentagons the additional triangles have no $3$ corner. The unchanged links still satisfy separation.

Mark as optional every common $66$ base of two matching triangles in the applicable list. These pairs have disjoint interiors because each triangle has a unique such base. A candidate original fan gives a nonnegative solution of equilibrium positive on all mandatory walls, by assigning zero on the inserted walls.

The **support** of a solution consists of its positive walls. Addition takes unions of supports. There are finitely many walls, so whenever a solution exists there is one whose support contains every feasible support. Deleting the other walls only rejoins reflected triangles into convex quadrilaterals, as in the convexity argument above. If the original fan existed, the greatest support would give a solid since it contains the old support. Its fan refines the original and its node words are still permitted. Unrestricted maximality forces equality with the original. Thus retaining just the greatest support cannot lose a maximal fan.

To find it, seek a strictly positive solution on the current columns of the equilibrium matrix. If none exists, Stiemke's theorem of alternatives supplies a linear combination of rows nonnegative on all columns and positive on at least one. Those positive columns must have weight zero in every nonnegative solution. A mandatory one excludes the map. Otherwise remove the forced zeros and repeat. In a local basis of two consecutive unit directions $u_0,u_1$ of a regular $j$-fold compass, the recurrence is

$$
u_{k+2}=2\cos(2\pi/j)u_{k+1}-u_k .
$$

Use the sixfold compass for words involving $3$ and $6$. All these equilibrium calculations are exact over $\mathbb Q(\sqrt{2},\sqrt{5})$.

## Necessary conditions on an unfinished disc

A filling can be followed from any exposed side by adding its next chamber or identifying two exposed sides in reverse, as in §4 of the paper. Extra contacts of a newly placed chamber can be made later. Keep repeated occurrences of a boundary point separate until identification is required. If $q_i$ is the angle already occupied at a boundary occurrence, its missing angle is $360-q_i$. Summing spherical excess over the filling and using Euler's formula gives the remaining area

$$
360+\sum_i(180-q_i).
$$

At a filled angle the sides must be paired immediately. An open region must have positive area and at least three sides, since distinct minor arcs cannot form a digon. Its sectors must complete to allowed node words.

**Area and parity.** Count letters $4$ modulo four, letters $5$ exactly and unoriented sides $33,44,45,55,48,4(10)$ modulo two, identifying $6$ with $3$ for the side counts. The final counts are $0,5N_5$ and six zeros since each interior wall occurs twice. Tabulate sums of these counts together with area and the presence of a pentagon. Starting with the empty sum, add each allowed word in increasing order of total area. Every multiset of chambers occurs by induction on area. If the required remainder is absent, no gluing can work.

**Equilibrium.** A completed node gives equations already. Opposite sides at a rectangle have equal weights. A relation $u=v+w$ with $u=v$ forbids a mandatory $w$. In the remaining triangle-free case with $N_5=1$, the priority order has removed all words involving $8,10$. Hence all equilibrium equations except at the single $C_5$ have rational coefficients in local bases. They imply the last equation in any actual drawing, since the rotated increments cancel in pairs in space. A strictly positive solution of the rational system can be chosen rational by density. The minimal polynomial $1+X+X^2+X^3+X^4$ of a primitive fifth root of unity forces the five weights there to be equal for this choice.

**Gaps between known walls.** Intersect the intervals for the two banks of each wall. Cover $[-1,1]$ by $64$ closed intervals. For each sector retain every pair of intervals on its flanks that the link formulas permit, ranging any further unknown input over its whole domain. Compose these relations along a chain and take the union over ways to fill its angle. At a constant node with the bound $h_m$, a wall attaining at least $h_m$ in cosine must be reachable in at most $\lfloor m/2\rfloor$ steps in one of the two senses. Comparison with a fixed strict or weak reference link also gives a necessary test. Once a strict difference is forced, four sign changes must remain possible. This uses the sign lemma, so there is no assumption about the density of reference links.

Interval operations round outwards. An interval containing zero in a denominator gives no exclusion by division. Subdivision covers both closed halves and rules out the parent only when both fail. A limit on the number of subdivisions leaves a case undecided.

## Certificates for a closed map

### Strict links

The search starts at every triangle and transfers the determined cosines to neighbouring chambers as above. An incompatible value, a failed strict inequality or two different answers for one wall exclude a strict solution. If all walls are determined consistently, spherical development gives the spherical map.

When propagation stops we can verify all links simultaneously. Write $b_i=2c_i$ and $y_e=s_i s_{i+1}z_i$ at the wall $e$ leaving corner $i$, indexing by position in the link. The sine products agree on the two banks, since $\sin\alpha_3=\sin\alpha_6$. Four times the Gram matrix of the polar vertices has entries

$$
 G_{ii}=4,\quad G_{i,i+1}=2b_i,\quad
 G_{i,i+2}=b_i b_{i+1}-4y_e.
$$

These specify every entry for at most five vertices. Repeated assignments must agree. Check $|z_i|<1$, positive definiteness of the leading $3$ by $3$ principal block $L$, and $G_{ij}=r_i L^{-1}r_j^{\mathsf T}$, with $r_i$ the first three entries of row $i$. Thus the matrix has rank three and is positive semidefinite. Positive determinants of every cyclic triple of the $r_i$ give strict convexity in a common orientation.

A proposed solution gives the entries by rational polynomials at a real algebraic number. Opposite endpoint signs and a nonzero derivative on a rational interval isolate a root. Polynomial remainders prove equalities, interval bounds prove strict signs. For example, for a polynomial $p(X)=\sum_j p_j X^j$ on an isolating interval $[a,b]\subset[-2,2]$, the sign at $a$ persists whenever

$$
|p(a)|>(b-a)\sum_{j\ge1}j|p_j|2^{j-1}.
$$

This follows from the mean value theorem and applies to the derivative check as well. A numerical fit merely suggests a certificate. Failure to find one leaves the case open.

### A weak system ruling out a strict one

Choose a nonempty set of proposed zero walls. Contract them on both banks. In a polar link this joins two consecutive sides to one of their combined length, less than $\pi$. Use disjoint joins leaving at least three sides and verify the shorter links strictly. Reinserting a point on a side gives a positive linear combination of its two endpoints. Cyclic determinants are therefore nonnegative and any four vertices have rank three, since no side contains two insertions. The old cosines are unchanged, with $z=1$ on each vanishing wall. By the global sign comparison such a certificate excludes a strict metric.

## Thirty obstructions from regular unit facets

When all nodes are constant of orders three to five, the unit weights balance. A strict spherical drawing would thus give a polyhedron with regular unit facets. This argument also works after joining two $466$ or two $566$ triangles across their $66$ base if the resulting nodes have the indicated orders. The two angles formed are $120^\circ$ and the joined chamber is strict by the convexity argument for an erasure. Use the unit weights on the joined map.

### A different convex realization of the intrinsic metric

Triangulate the prescribed intrinsic surface. A diagonal flip in a convex unfolded quadrilateral preserves the metric. The certificate records these flips and the resulting lengths, together with a convex hull for the new triangulation.

Fix a frame and impose the symmetry constraints that keep each proposed flat face planar. For each such face the certificate checks that the internal diagonals triangulate the original regular polygon and that no boundary edge was removed. Keep the squared-distance equations for the genuine edges and choose independent coordinate variables. For the resulting square system $F(x)=0$, take a closed box $X$ about $x_0$ and enclose all Jacobians on $X$ in an interval matrix $J$. The check proves invertibility throughout $J$ and the inclusion $x_0-J^{-1}F(x_0)\subset X$. Indeed the average $A(x)$ of the derivative along the segment from $x_0$ to $x$ belongs to $J$. Brouwer's theorem gives a fixed point of $x\mapsto x_0-A(x)^{-1}F(x_0)$ in $X$. At that point $F(x)=F(x_0)+A(x)(x-x_0)=0$.

The exact root supplied by the inclusion has the prescribed distances. Strict supporting inequalities against every vertex outside each face and convexity within flat faces verify the hull.

In $27$ cases it has more genuine edges than prescribed and in one case a genuine edge has nonunit length. Alexandrov's uniqueness theorem for the convex realization of an intrinsic polyhedral metric excludes the proposed regular-faced surface.

### The two reflection obstructions

In both remaining cases a symmetry of the incidence map gives a one-variable contradiction. All the squares and edges used below are checked in the map. Rename the five fixed vertices of the witness $6,1,15,4,9$ and the six moving ones on one side $0,5,10,14,2,8$, in the order of the certificate. The other six are their images. An involution exchanges

$$
 (0,3),\ (2,7),\ (5,11),\ (8,13),\ (10,12),\ (14,16)
$$

and fixes $1,4,6,9,15$. By Cauchy rigidity it acts as a reflection, since it fixes three noncollinear vertices. Use height perpendicular to its plane, with vertex $0$ positive. The vertices $0,5,10,14$ lie on the same side, since the edges of this chain cannot cross their reflected edges. Vertices $0,10,14$ have height $1/2$ by their unit edges to their images. The square $(6,0,5,10)$ gives height $1$ at $5$.

Project onto the mirror plane, taking the projection of $5$ as origin. Write $y_j$ for these two-dimensional projections. Each of $0,10,14$ is joined to $5$ by a unit edge, so $y_0,y_{10},y_{14}$ have squared length $3/4$. The distances $|y_0-y_{10}|=\sqrt{2}$ and $|y_{10}-y_{14}|=1$ give

$$
 y_0\cdot y_{10}=-1/4,\qquad y_{14}\cdot y_{10}=1/4,
 \qquad 12y_0\cdot y_{14}\in\{-9,7\}.
$$

The two possible dot products follow by resolving both vectors along and perpendicular to $y_{10}$.

The square $(2,4,9,8)$ gives equal heights $h$ at $2,8$. Take the first axis along $4$ to $9$ and the second in the direction $y_2-y_4$, whose length is $s=\sqrt{1-h^2}$. This length cannot vanish, since the unit triangle $(1,2,4)$ requires $(y_1-y_4)\cdot(y_2-y_4)=1/2$. The unit edges from $5$ to $2$ and $8$ now give

$$
 y_2=(-1/2,q),\qquad y_8=(1/2,q),\qquad
 q^2=3/4-(1-h)^2.
$$

Set $t=1/(2s)$ and $r=\sqrt{1-t^2}$. Then $y_1=(-1/2\pm r,q-s+t)$ and the same formula applies to $y_{15}$ after negating its first coordinate, by the unit edges from $15$ to $8,9$. The signs for the two vertices are independent.

Write $(x,y)$ for $y_0$, or for $y_{14}$ with its first coordinate negated. The corresponding unit edges to $2,1$ or $8,15$ require

$$
 -x+2qy=h,\qquad
 (x+1/2\pm r)^2+(y-q+s-t)^2=3/4 .
$$

The first equation and $x^2+y^2=3/4$ give

$$
 R=1/4+q^2,\quad a=h/(2R),\quad b=\pm\sqrt{3/(4R)-a^2},
 \qquad (x,y)=(-a/2+qb,qa+b/2).
$$

Only $0\le h\le1$ is possible by the bounds on $q^2,s^2$. For each sign of $q$, keep each sign of $b$ for which the second equation is possible. For two surviving pairs $(x,y),(u,v)$ one must have $12(-xu+yv)\in\{-9,7\}$. Outward interval bisection of $[0,1]$ excludes all choices in $53$ terminal intervals.

## Comparing with a certified finer fan

A successful comparison can dispose even of a map whose realizability remains undecided. In a certified finer fan place the old nodes injectively. Preserve angles by sums of successive sectors, using one orientation throughout. Trace each old wall along fine walls, continuing straight through intermediate nodes. Require simple paths with disjoint interiors avoiding all old nodes and with the prescribed reverse directions at their ends. Require strictly more chambers in the finer fan.

These conditions are necessary for proper refinement. Conversely, suppose the old map realizable. Copy its edge lengths along the paths and give every other fine wall weight zero. At old nodes the angles give equilibrium, and elsewhere equal opposite weights cancel. By the equilibrium argument this gives a coarsening with bends precisely along the paths. Its dimension is three since the jumps around two nonparallel old nodes span their two tangent planes. The cyclic orders identify the old chambers. The global sign comparison now identifies the fan up to an isometry. Thus a successful comparison excludes the old map from the maximal fans whether or not it is realizable.

Conversely, any strict refinement supplies precisely such paths, since the old corners remain corners and their intervening walls subdivide. Trying all placements with both orientations therefore decides incomparability of two certified fans.

## Accounting for the result

The combined comparison uses the eleven constructions, the closed candidates that pass the preliminary tests and equality of labelled maps up to reflection. A member of any of the four infinite series of order $n$ has a label at least $n$. It suffices to compare with their defining constructions up to the greatest label present.

| Disposition | Maps |
| --- | ---: |
| Contradictory forced lengths or link constraints | 11,853 |
| Weak system with a zero wall | 9,214 |
| Obstruction from regular unit facets | 30 |
| Member of one of the four infinite series | 7 |
| Placement in a strictly finer certified fan | 4,963 |
| Surviving fan | 141 |
| **Total** | **26,208** |

The first three rows give the $21{,}097$ impossibilities in the paper. The placement row requires a proof of refinement only conditional on realization of the source. Every surviving fan has a strict realization and positive equilibrium or is a verified construction. None properly refines another. Since every proper refinement increases the chamber count and §4 of the paper bounds that count, every fan outside the four infinite series lies below a maximal fan in the same order. The search covers every such maximal fan, so a proper refinement of a survivor in that order would contradict the final pairwise comparisons.
