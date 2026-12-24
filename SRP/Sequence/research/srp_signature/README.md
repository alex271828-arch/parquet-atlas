# The signature of the uniform-load matrix in SRP Atlas 1.62

[signatures.csv](signatures.csv) records the inertia of the full symmetric $n\times n$ matrix $T$ in the order **positive, zero, negative**. Each polygon is triangulated by the fan from the first vertex of its stored cycle. This choice matters since changing the diagonals can change $T$. The result concerns this particular choice.

All 1,446 stored realizations have nullity three. Exactly the weakly convex ones have inertia $(1,3,n-4)$. The table below excludes the two infinite families.

| Positive eigenvalues $p$ | Pass entries | Up to reflection |
|---:|---:|---:|
| 1 | 365 | 330 |
| 2 | 383 | 322 |
| 3 | 292 | 227 |
| 4 | 185 | 137 |
| 5 | 93 | 67 |
| 6 | 65 | 54 |
| 7 | 9 | 7 |
| 11 | 28 | 24 |
| 16 | 8 | 8 |
| **Total** | **1,428** | **1,176** |

Each row represents inertia $(p,3,n-p-3)$. The 18 additional stored prisms and antiprisms all have $p=1$. Both hands of each mirror pair were computed independently. The column **interior** copies the Atlas count of interior vertices for comparison.

## Computation

Run [check.py](check.py) from the Sequence directory with the [paper dependencies](../README.md) installed. Supply a new `--output` path to preserve the reference CSV.

~~~sh
python -B research/srp_signature/check.py --workers 3 --output signatures-recomputed.csv
~~~

The script compares the SHA-256 digest of [Atlas 1.62](../../output/atlas-1.62/SRP%20Atlas.html) with the digest in [summary.json](../../output/atlas-1.62/summary.json).
The calculation assumes the certified labelled coordinate tables. It uses [the catalogue checks](../srp_plan_checks.py) to enclose their algebraic values with Arb at 384-bit working precision and to check weak convexity independently of the signature. A separating linear functional certifies each extreme vertex. A strict interior witness suffices to disprove weak convexity.

Let $P$ have rows $p_i$ translated to their arithmetic centroid. For each triangulation edge $e=ij$ put $b_e=e_i-e_j$ in the standard basis of $\mathbb R^n$ and $D_e=b_e b_e^t P$. Define

$$
H_{ef}=\langle D_e,D_f\rangle_F,\qquad
d_e=\langle D_e,P\rangle_F=\|p_i-p_j\|^2,\qquad
Hw=d,\qquad T=I-\sum_e w_e b_e b_e^t .
$$

Here the inner product is the sum of entrywise products. A successful interval solve proves that $H$ is nonsingular. Thus the $3n-6$ matrices $D_e$ are independent. They have zero resultant and torque, and these six constraints are independent since $P$ spans space. Consequently they form a basis of the balanced loads. The centered load $P$ is balanced, so the normal equations give $\sum_e w_eD_e=P$ exactly. This proves $TP=0$ and $T\mathbf1=\mathbf1$. It also proves uniqueness among symmetric matrices satisfying these equations and supported off the diagonal on the triangulation edges.

Choose three independent rows of $P$ by a determinant test. Deleting their indices from $T$ restricts its form to a complement of the known kernel columns. Symmetric elimination on this principal submatrix proves each pivot sign by a strict interval inequality. When needed, replacing a basis vector by its sum with another gives a diagonal pivot. Every pivot is nonzero, so the three coordinate columns span the entire kernel. Midpoints guide pivot selection only. There is no numerical eigenvalue threshold.

## Relation to the polar Hessian

For an oriented triangle $f=ijk$, let $z_f(s)$ solve $p_i\cdot z_f=s_i$ and the corresponding equations at $j,k$. The signed polar Hessian $M(s)$ has off-diagonal entry on $ij$ given by the coefficient of $p_i\times p_j$ in $z_f(s)-z_g(s)$, where $g$ traverses the edge oppositely. With $A=M(\mathbf1)$ the polar identities give

$$
M(s)P=0,\qquad M(s)\mathbf1=As .
$$

If $As=0$, the off-diagonal coefficients of $M(s)$ give a dependence among the $D_e$. They must vanish. Adjacent triangles then have equal poles, hence all have a common pole $z$ and $s=Pz$. Thus $\ker A=\operatorname{im}P$ and $Ah=\mathbf1$ is solvable. By uniqueness, $M(h)=T$. This argument applies wherever all triangle determinants are nonzero, using signed volumes if needed. For every weakly convex entry the check also verifies that all oriented determinants have the same strict sign.

The only exceptions to the polar construction are **4.[51].2** and **4.[53].2**. In each, vertex 0 equals the centroid by exact algebraic comparison. The equilibrium construction still gives a unique matrix with inertia $(2,3,8)$. Both realizations have an interior vertex.

## Infinite families

Write $m\ge3$ for the base size, $n=2m$ and $\theta=\pi/m$. At constant support the polar points of the triangles of each polygon coincide, so the added diagonals have zero weight. Vertex transitivity gives $A\mathbf1=a\mathbf1$ with $na=6\operatorname{Vol}(P^\circ)>0$ by homogeneity of polar volume. The constant solution $h=\mathbf1/a$ gives $T=A/a$.

For the prism, symmetry and the two equations for $T$ give vertical and rim weights $1/2$ and $1/(4\sin^2\theta)$. Fourier modes on the two rings with equal or opposite values have eigenvalues

$$
\frac{1\pm1}{2}-\frac{\sin^2(k\theta)}{\sin^2\theta},\qquad 0\le k<m.
$$

Only $(0,+)$ is positive. The zeros are $(0,-),(1,+),(m-1,+)$.

For the antiprism, number the vertices alternately along the two rings. The weights at steps $\pm1,\pm2$ are $1/4$ and $1/[8(1-\cos\theta)]$. The eigenvalues are

$$
\frac{(1+\cos(k\theta))(\cos(k\theta)-\cos\theta)}
     {2(1-\cos\theta)},\qquad 0\le k<2m .
$$

Only $k=0$ is positive and exactly $k=1,m,2m-1$ vanish. Thus both families have inertia $(1,3,2m-4)$ for every $m$.
