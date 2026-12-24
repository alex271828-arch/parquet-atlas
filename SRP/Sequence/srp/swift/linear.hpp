#pragma once
#include "links.hpp"

// Auxiliary variables are half-fold angles in [-pi/2,pi/2].
struct AngleBox {
    I a[MaxE];
};
struct Arc {
    I m, l, r, u, w;
};
struct Line {
    I a, b, r;
};
Arc arc(const Type &t, const int *e, const Fold *x, int &i, int len) {
    I p = 1, q = 0, r = 0;
    // Propagate the three rows of the arc rotation.
    I U = 0, V = 1, W = 0, S = 0, T = 0, A = 1;
    while (true) {
        I co = t.b[i].c, si = t.b[i].s;
        auto turn = [](I &a, I &b, I u, I v) {
            I z = a * u + b * v;
            b = b * u - a * v;
            a = z;
        };
        turn(p, q, co, si);
        turn(U, V, co, si);
        turn(S, T, co, si);
        i = (i + 1) % t.n;
        if (!(len & (1 << i)))
            return {p, U, S, q, r};
        Fold y = x[e[i]];
        turn(q, r, y.c, y.s);
        turn(V, W, y.c, y.s);
        turn(T, A, y.c, y.s);
    }
}
Line equation(const Type &t, const int *e, const Fold *x, int i, int known) {
    Arc B = arc(t, e, x, i, known), C = arc(t, e, x, i, known), A = arc(t, e, x, i, known);
    return {A.u * B.l + A.w * B.r, A.w * B.l - A.u * B.r, C.m - A.m * B.m};
}
bool excludes(I a) { return a.h < 0 || a.l > 0; }
bool possible_pair(Line p, Line q, Fold f) {
    if (excludes(p.a * f.c + p.b * f.s - p.r) || excludes(q.a * f.c + q.b * f.s - q.r))
        return false;
    I x = p.r * q.b - p.b * q.r, y = p.a * q.r - p.r * q.a, z = p.a * q.b - p.b * q.a;
    return !excludes(sq(x) + sq(y) - sq(z)) && !apart(x, z * f.c) && !apart(y, z * f.s);
}
struct Plane {
    int vertex, slot, known;
};
struct RowEq {
    double a[MaxE];
    double b, r;
};
// Elimination on a rectangular interval system. Coefficients are doubles,
// the right-hand radii also absorb every coefficient rounding error.
bool gauss(RowEq *A, int m, int n, double *w, double *centre, I *dom) {
    int rank = 0, order[MaxE];
    for (int i = 0; i < n; i++) {
        int pivot = -1;
        double best = 1e-7;
        for (int j = rank; j < m; j++)
            if (abs(A[j].a[i]) > best)
                best = abs(A[j].a[i]), pivot = j;
        if (pivot < 0)
            continue;
        swap(A[rank], A[pivot]);
        auto &x = A[rank];
        order[rank] = i;
        for (int j = rank + 1; j < m; j++) {
            auto &y = A[j];
            if (y.a[i] == 0)
                continue;
            // The chosen multiplier is an exact real. Retain the rounding
            // error in the eliminated entry, even if the quotient is inexact.
            double factor = y.a[i] / x.a[i];
            double total = abs(y.b) + abs(factor * x.b);
            y.b -= factor * x.b;
            for (int k = 0; k < n; k++) {
                double a = y.a[k], b = factor * x.a[k];
                total += (abs(a) + abs(b)) * w[k];
                y.a[k] = a - b;
            }
            y.r += abs(factor) * x.r + abs(y.a[i]) * w[i];
            y.a[i] = 0.;
            y.r += (total + y.r) * 1e-12 + 1e-200;
            if (!isfinite(y.r) || !isfinite(y.b))
                return true;
        }
        rank++;
    }
    for (int j = m - 1; j >= 0; j--) {
        auto &q = A[j];
        int p = j < rank ? order[j] : -1;
        I r = I(q.b) + I(-q.r, q.r);
        for (int k = 0; k < n; k++)
            if (k != p && q.a[k])
                r = r - q.a[k] * (dom[k] - centre[k]);
        if (p < 0) {
            if (excludes(r))
                return false;
            continue;
        }
        double x = q.a[p];
        if (x < 0)
            r = -r;
        dom[p] = cap(dom[p], centre[p] + r / abs(x));
        if (dom[p].l > dom[p].h)
            return false;
    }
    return true;
}
