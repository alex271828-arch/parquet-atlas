# Four-dimensional maxima of vertex variance

For each of the five Atlas maps without a weakly convex SRP the maximum
variance in arbitrary dimension is attained by a **unique realization of
affine dimension four**. Uniqueness is up to an isometry of the affine
spans preserving the vertex labels. We prescribe unit regular faces,
allow even self-intersections, and use the mean squared distance from
the centroid, $\mathcal V(X)=N^{-1}\sum_i\|x_i-\bar x\|^2$.

| Atlas map | Largest SRP variance | Unrestricted maximum | Signature on face constraints | Full extension |
|---|---:|---:|---:|---:|
| `4.[23]` | 0.882471402 | 0.948414397 | (1,4,4) | (1,4,7) |
| `5.[46]` | 0.794884962 | 0.802168561 | (1,4,3) | (1,4,6) |
| `5.[66]` | 0.936283176 | 0.937796140 | (1,4,4) | (1,4,7) |
| `5.[81]` | 0.781032192 | 0.789179455 | (1,4,3) | (1,4,6) |
| `5.[84]` | 0.735623059 | 0.740530467 | (1,4,1) | (1,4,5) |

At each maximum the equilibrium equations of Section 11 are inconsistent,
even if all face diagonals are allowed. The signatures refer to the
modified operator defined below. All prescribed polygons are exposed
two-faces of the four-dimensional convex hull, with one qualification.
On `5.[66]` four triangles tile two exposed rhombi in pairs. Thus the prescribed
sphere is embedded. A four-dimensional realization is not itself an
SRP in the three-dimensional classification.

Run these commands from the Sequence directory with the [paper dependencies](../README.md) installed.

~~~sh
python -B research/srp_four_dimensions/check_5_84.py
python -B research/srp_four_dimensions/check_4_23.py
python -B research/srp_four_dimensions/check_other_three.py
~~~

The scripts print the maximizing coordinates in Atlas vertex order.
The [Atlas checks](../srp_plan_checks.py) verify the list of maps with no
weakly convex member. The SRP column uses the exact coordinate tables
of Atlas 1.62. The derivation for `5.[84]` needs no numerical solver.

## A direct proof for 5.[84]

This map has nine triangles, two squares and a pentagon. Use the zero-based
vertex labels of Atlas 1.62. Put
$$
 q=\sqrt[4]{5},\qquad \varphi=(1+\sqrt5)/2,\qquad
 c=\varphi/2,\qquad A=c^2,\qquad B=A+1/4 .
$$
The maximum in arbitrary dimension and the variance of the sole SRP are
$$
 \mathcal V_*=\frac{131+13\sqrt5-8q}{200},\qquad
 \mathcal V_{\rm SRP}=\frac{127+9\sqrt5}{200},\qquad
 \mathcal V_*-\mathcal V_{\rm SRP}=\frac{(q-1)^2}{50}.
$$

### Two scalar products determine the metric

In **any** facewise realization take the midpoint of $78$ as origin and put
$u=x_8-x_7$. The two squares $(8,7,9,4)$ and $(2,4,9,5)$ and the pentagon
$(1,3,6,7,8)$ give the following table. The first vertex in a pair takes the plus sign.

$$
 \begin{array}{c|c@{\qquad}c|c}
 i & x_i & i & x_i\\ \hline
 8,7 & \pm u/2 & 1,6 & L\pm c u\\
 4,9 & V\pm u/2 & 3 & \varphi L\\
 2,5 & 2H\pm u/2 & 0 & Y
 \end{array}
$$

Here $u$ is a unit vector perpendicular to $L,V,H$ and also to $Y$, since
$01$ and $06$ have equal lengths. The squares give $|V|=|2H-V|=1$.
The pentagon gives $|L|^2=B$. The lengths of $01$ and $03$ give
$|Y-L|^2=1-A$ and $|Y-\varphi L|^2=1$, whence $|Y|^2=3/4$ and
$L\cdot Y=A$. The edges $14,12,02$ now give $L\cdot V=1/2$ and
$L\cdot H=Y\cdot H=|H|^2$. Thus, writing $t=|H|^2$ and $s=Y\cdot V$,
the Gram matrix of $L,V,Y,H$ is
$$
 D=\begin{pmatrix}
 B&1/2&A&t\\
 1/2&1&s&t\\
 A&s&3/4&t\\
 t&t&t&t
 \end{pmatrix}.
$$
Conversely the table and these scalar products give all the prescribed
face distances. No spatial symmetry of a competitor has been assumed.

### A single square gives the bound

Expanding about the centroid gives
$$
 100\mathcal V(X)=(113+11\sqrt5)/2+4(5-\sqrt5)t-4s.
$$
Put $W=V-L+\varphi(Y-L)$. Then $W\cdot H=0$ and $W\cdot L=-\varphi/2$.
Using $D$ to expand the square gives
$$
 \boxed{\quad 50\varphi\bigl(\mathcal V_*-\mathcal V(X)\bigr)
          =\|W+2q(L-H)\|^2 .\quad}
$$
At equality the inner products of the vanishing vector with $L$ and $V$
give, successively,
$$
 t=B-\frac{\varphi}{4q},\qquad s=\frac{1+q-\varphi}{2}.
$$
This fixes the entire Gram matrix. Hence all maximizers are congruent, with labels preserved.

### Coordinates for equality

Set
$$
 b=\sqrt{\frac{\varphi}{4q}},\qquad
 a=b\sqrt{q^3-1},\qquad d=qb\sqrt{q-1}.
$$
In the table take $u=e_4$ and use the following vectors in the first
three coordinate directions.
$$
 H=(a,0,0),\qquad L=(a,b,0),\qquad V=(a,(1-q)b,d),\qquad
 Y=(a,(1-q/\varphi)b,-d/\varphi).
$$
Substitution gives $D$ with the stated values of $s,t$ and makes the
square vanish. The vectors $H,L,V,u$ are independent since $abd>0$.
All four lie in the span of vertex differences. The unique optimum
therefore has affine dimension exactly four.

### What happens to the operator

With $P$ the maximizing configuration, the row at vertex $3$ would require
$$
 p_3-\bar p=\sum_j w_{3j}(p_3-p_j).
$$
Even with every chord of every face the possible neighbours are only
$0,1,6,7,8$. All the differences belong to $\operatorname{span}(L,Y,u)$.
However
$$
 10\bar p=(2+\varphi)L+4H+2V+Y.
$$
Eliminating $V$ with the equality relation leaves coefficient $4+4q$
on $H$. Since $L,Y,H,u$ are independent, the row equation is impossible.
Thus the original sparse $T$ has no signature here.

There is an explicit replacement. Write $m_{ij}=(x_i+x_j)/2$ and define
$R$ by taking as the rows of $R^t X$ the four expressions
$$
 \begin{split}
 &(x_4-x_9)-(x_8-x_7),\qquad (x_2-x_5)-(x_4-x_9),\\
 &(x_1-x_6)-\varphi(x_8-x_7),\qquad
 x_3-m_{78}-\varphi(m_{16}-m_{78}).
 \end{split}
$$
These vanish on all competitors. Define $k$ by
$$
 k^tX=m_{49}+\varphi x_0+(2q-\varphi^2)m_{16}
                  -q(m_{25}+m_{78}).
$$
This is precisely the vector in the square, in translation-invariant form.
With $J=\mathbf1\mathbf1^t/10$ set
$$
 \widehat T=J-\frac{kk^t}{5\varphi}-RR^t.
$$
The four columns of $R$ are independent, and $k$ is independent of them
by its coefficient at vertex $0$. All five are orthogonal to $\mathbf1$
and to the centred coordinate columns of $P$. Thus
$\operatorname{sgn}\widehat T=(1,4,5)$ in positive, zero, negative order.
On $\ker R^t$ the restricted quadratic form has signature $(1,4,1)$.
The square identity is exactly
$$
 \operatorname{tr}\bigl(X^t(J-\widehat T)X\bigr)
       =10\bigl(\mathcal V_*-\mathcal V(X)\bigr).
$$

## How the signature argument extends

For each polygon take its affine dependencies, extended by zeros to the
other vertices. Let $R$ contain a basis of their span, $U=\ker R^t$,
$\Pi$ the orthogonal projector onto $U$ and $J=\mathbf1\mathbf1^t/N$.
Every coordinate column of every realization lies in $U$. In particular
$\mathbf1\in U$.

Take $b_e=e_i-e_j$ on the edges of a triangulation and set
$$
 T_0=I-\sum_e w_e b_e b_e^t,\qquad T_U=\left.\Pi T_0\Pi\right|_U.
$$
The appropriate equilibrium equation is $T_U P=0$ for the centred
maximizer $P$. This only asks that the unbalanced part of each load
belong to the span of the affine face relations. For every admissible
competitor the quadratic form agrees with the original weighted edge form
because its columns lie in $U$. In particular, for centred $X$,
$$
 \operatorname{tr}\bigl(X^t(J-T_U)X\bigr)
   =\sum_e w_e\ell_e^2-N\mathcal V(X)
   =N(\mathcal V(P)-\mathcal V(X)).
$$
Here the second equality follows by evaluating the first at $P$.
If $P$ has affine dimension $d$ and $T_U$ has signature
$(1,d,\dim U-d-1)$, this proves the bound. Equality confines the columns of
$X$ to the column space of $P$. To infer congruence one must still exclude
nonisometric affine maps preserving all face metrics. Each certificate
checks uniqueness of the maximizing Gram matrix, which suffices.

One may extend $T_U$ by $-I$ on $U^\perp$ to obtain signature
$(1,d,N-d-1)$ on the full vertex space. Such extensions are nonunique.
The explicit matrix for `5.[84]` above has the same restricted quadratic
form and full signature. Only the restricted form matters for the proof.

### Checking the bound by Gram matrices

Choose the columns of $C$ to be a basis of $U\cap\mathbf1^\perp$.
Writing $X=CA$ and $G=AA^t$ parametrizes centred competitors in arbitrary
dimension. The conditions on $G$ are
$$
 G\succeq0,\qquad
 \langle C^t b_e b_e^t C,G\rangle=\ell_e^2,\qquad
 N\mathcal V(X)=\langle C^t C,G\rangle ,
$$
where $\langle D,G\rangle=\operatorname{tr}(DG)$ for symmetric matrices.
All chords of a face may be used. On $U$ any three noncollinear vertices
of a face determine the other vertices by affine combinations, so the
three squared lengths of a triangle determine the remaining squared distances
linearly. This justifies using either a triangulation or all chords.

The certificate consists of a feasible $G_*$ of rank four and a matrix
$Z\succeq0$ of rank $\dim U-5$ such that
$$
 G_* Z=0,\qquad
 \langle C^t C+Z,G\rangle\ \text{is constant on the entire affine
 space of the metric equations}.
$$
Then $N(\mathcal V_*-\mathcal V)=\langle Z,G\rangle\ge0$.
The constant-form condition says precisely that $C^t C+Z$ belongs to
the span of the edge forms, giving the weights above. With
$C^+=(C^t C)^{-1}C^t$, the full matrix can be taken to be
$$
 \widehat T=J-(C^+)^t Z C^+-(I-\Pi).
$$
The two subtracted matrices act on orthogonal subspaces and their ranks
sum to $N-5$. This gives the claimed inertia directly.

### What the interval certificates verify

In `check_4_23.py` the three squares give three independent relations.
The centred chart has eight columns and a twelve-parameter Gram family.
An involution splits a symmetric candidate into blocks of orders six
and two. The dual bound is checked on the **full** family. The mixed block
annihilates the dual kernel factor at equality, forcing both symmetry-breaking
parameters to vanish. Thus no averaging assumption enters uniqueness.
The input [root_4_23.json](root_4_23.json) records the rational centre and radius
of the isolating box for this map. The script checks the face
list against Atlas 1.62 and reconstructs the equations independently.

For `5.[46]`, `5.[66]` and `5.[81]`, [seed_other_three.json](seed_other_three.json) supplies starting values for Newton iteration.
The script [check_other_three.py](check_other_three.py) builds
the affine constraints of a square and a pentagon over $\mathbb Q(\sqrt5)$.
A map involution splits the centred coordinate space into even and odd
subspaces of dimensions $5+2$, $6+2$ and $5+2$, respectively. To find the
bound it suffices to seek a block diagonal maximizing Gram matrix and
a block diagonal dual matrix. The omitted mixed directions are orthogonal
to both the objective matrix and the dual. Uniqueness is tested on
all $7,12,8$ free Gram parameters respectively, including the mixed ones.

The interval calculations factor $Z=K W K^t$ with $K$ having an identity
block at the bottom. The equations impose $GK=0$ and zero derivatives of
$\langle C^tC+Z,G\rangle$ along the free directions of the metric equations.
Once the upper rows of $GK$ vanish, the remaining block equals $K^tGK$
and is symmetric, so only its upper triangle is required.

For each system $F=0$, the scripts verify an approximate inverse $B$ of its
Jacobian and a box of radius $\rho$ around $x_0$ by the inequalities
$$
 \|BF(x_0)\|_\infty<\rho/2,\qquad
 \sup_{\text{box}}\|I-BF'(x)\|_\infty<1/2 .
$$
Thus $x\mapsto x-BF(x)$ is a contraction of the box into itself
and the Jacobian is nonsingular there. Positive principal blocks
and the kernel equations at the exact root prove the ranks.
For fixed dual factors the equality equations $GK=0$ are linear in
the primal parameters. In the three pass 5 interval checks the full
coefficient matrix has independent columns. In `4.[23]` the mixed
parameters vanish as above, and a second solution would give a
Jacobian kernel vector.

For `4.[23]` the 30 triangulation loads and the radial load are linearly
independent. The determinant of their Gram matrix exceeds $2{,}023{,}871$.
Adding a second diagonal of a square does not enlarge the span, since
the two diagonal loads sum to the four side loads by the parallelogram
identity. The other maps each have a local obstruction at a single
vertex, as illustrated above for `5.[84]`.

The exposure tests use supporting hyperplanes. For `5.[84]` exact determinant
signs give supporting hyperplanes whose common vertices are precisely the
vertices of each prescribed face. For the remaining maps the checkers construct
strict supporting functionals by interval determinants, joining the two
pairs of coplanar triangles on `5.[66]` as explained next.

### The two rhombi of 5.[66]

At the maximum the reflection acts on a three-dimensional even subspace
and a one-dimensional odd subspace. Work in the even space with centroid
$O$ and put
$$
 A=x_0,\quad B=x_1,\quad C=(x_2+x_3)/2,\quad D=(x_4+x_5)/2,
 \qquad M=(A+B)/2 .
$$
The odd components of $x_2$ and $x_4$ have length $1/2$, since the
reflection exchanges the endpoints of each of the unit edges $23$ and
$45$. They agree in sign by the coordinate check.

Rotate $A$ alone around $BC$. This preserves its distances to $B,x_2,x_3$,
and hence every prescribed face. Stationarity of variance forces $O$ to
lie in the plane $ABC$. Indeed the first variation of $N\mathcal V/2$ is
$\sum_i(x_i-O)\cdot\dot x_i$. Now rotate $A,B$ together around $CD$.
This also preserves the prescribed distances, including those to the
vertices in the two reflected pairs. Only the midpoint $M$ contributes
to the first variation, since the distance $AB$ is fixed. Consequently
$O,C,D,M$ are coplanar. As $O,C,M$ are noncollinear, $D$ lies in $ABC$.

Write $a=A-C$, $u=B-C$, $d=D-C$. The edge lengths give
$$
 |u|^2=|a|^2=3/4,\qquad |d|^2=1,\qquad
 u\cdot a=1/4,\qquad u\cdot d=1/2 .
$$
The projections of $a$ and $d$ perpendicular to $u$ are collinear and
both have squared length $2/3$. They are opposite since $a\cdot d<0$.
It follows that $a+d=u$, giving
$$
 x_0+x_4=x_1+x_2,\qquad x_0+x_5=x_1+x_3.
$$
Thus the triangles sharing $12$ form one rhombus and those sharing $13$
form another. The inequalities used here are strict interval checks.

