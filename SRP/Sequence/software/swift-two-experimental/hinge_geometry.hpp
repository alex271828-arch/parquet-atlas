#pragma once
// Necessary conditions on a simple spherical vertex link.  The including
// translation unit supplies outward-rounded I, Fold{c,s}, Sector{c,s,n}.
// Sector i goes from ray i to ray i+1, with the fold at ray i taken first.
// Upper and lower bounds that touch a degeneracy are kept unless the
// forbidden contact is proved.

namespace hinge_detail {
inline int sign(I a) { return (a.l > 0.) - (a.h < 0.); }
inline I clip(I a) {
    if (a.l < -1.)
        a.l = -1.;
    if (a.h > 1.)
        a.h = 1.;
    return a; // l > h means there is no unit-circle fit
}
// For consecutive rays A,B,C,D, x at B and y at C, this is
// det(A,B,D) / sin(AB).  The reverse arguments give det(A,C,D)/sin(CD).
inline I side(Fold x, Fold y, Sector b, Sector c) {
    return x.s * (b.s * c.c + b.c * y.c * c.s) + x.c * y.s * c.s;
}
inline I chain(Fold x, Fold y, Sector a, Sector b, Sector c) {
    // A.D from the three-sector chain A,B,C,D.
    return (a.c * b.c - a.s * x.c * b.s) * c.c - (a.c * b.s + a.s * x.c * b.c) * y.c * c.s +
           a.s * x.s * y.s * c.s;
}
} // namespace hinge_detail

// AB and CD cross precisely in the strict alternating-sign case when no
// triple is coplanar.  A positive dependence of their two endpoint pairs
// gives a common point on both minor arcs, even before the star is closed.
inline bool crossing(Fold x, Fold y, Sector beta, Sector gamma, Sector delta) {
    const int s = hinge_detail::sign(x.s);
    if (!s || hinge_detail::sign(y.s) != s)
        return false;
    return hinge_detail::sign(hinge_detail::side(x, y, gamma, delta)) == -s &&
           hinge_detail::sign(hinge_detail::side(y, x, gamma, beta)) == -s;
}

// At a four-star the two complementary chains must give the same endpoint
// dot product.  At a five-star the remaining three sectors all have angles
// >= pi/3 and no one exceeds the sum of the other two.  Their perimeter
// bound alone gives no improvement over the full cosine interval.
inline I cosine_bound(const Sector *sectors, int n, int i) {
    const I unit(-1., 1.);
    if (n != 4)
        return unit;
    Sector a = sectors[(i + 3) % 4], b = sectors[i], c = sectors[(i + 1) % 4],
           d = sectors[(i + 2) % 4];
    if (!(a.s.l > 0. && b.s.l > 0.))
        return unit;
    return hinge_detail::clip((a.c * b.c - c.c * d.c + c.s * d.s * unit) / (a.s * b.s));
}

// A,B,C,D in cyclic order.  Known hinge B and signed triple product of
// cut rays A,C,D.  The same-side placement of B,D relative to AC requires
// nested triangles.  Compare the two base-angle cosines at A and C using
// their positive common factors.  Equality gives coincident initial arcs.
inline bool crossed_four(Fold known, I tau, Sector a, Sector b, Sector c, Sector d) {
    const int s = hinge_detail::sign(known.s);
    if (!s || hinge_detail::sign(tau) != -s)
        return false;
    const I z = a.c * b.c - a.s * b.s * known.c;
    const I at_a = (d.s * b.c - a.s * c.c) + (a.s * d.c - d.s * a.c) * z;
    const I at_c = (c.s * a.c - b.s * d.c) + (b.s * c.c - c.s * b.c) * z;
    return (at_a.l >= 0. && at_c.h <= 0.) || (at_a.h <= 0. && at_c.l >= 0.);
}

// A,B,C,D,E in cyclic order, folds x at B, y at C.  Matching the two
// ways around from A to D bounds the fold at E.  Intersect the evaluation
// orders as each can be much tighter than the other.  The result can be empty.
inline I opposite_cosine(Fold x, Fold y, Sector a, Sector b, Sector c, Sector d, Sector e) {
    if (!(d.s.l > 0. && e.s.l > 0.))
        return I(-1., 1.);
    I p = hinge_detail::chain(x, y, a, b, c), q = hinge_detail::chain(y, x, c, b, a);
    if (p.l < q.l)
        p.l = q.l;
    if (p.h > q.h)
        p.h = q.h;
    if (p.l > p.h)
        return p;
    return hinge_detail::clip((d.c * e.c - p) / (d.s * e.s));
}

// For A,B,C,D,E in cyclic order only four folds are needed.  The unknown
// sign of det(A,B,D) determines whether AB meets CD or DE.  If it vanishes,
// D is a positive linear combination of A and B and lies inside the arc AB.
inline bool chain_crossing(Fold A, Fold B, Fold C, Fold E, Sector ab, Sector bc, Sector ea) {
    const int s = hinge_detail::sign(B.s);
    if (!s || hinge_detail::sign(C.s) != s || hinge_detail::sign(A.s) != -s ||
        hinge_detail::sign(E.s) != -s)
        return false;
    return hinge_detail::sign(hinge_detail::side(C, B, bc, ab)) == -s &&
           hinge_detail::sign(hinge_detail::side(E, A, ea, ab)) == s;
}
