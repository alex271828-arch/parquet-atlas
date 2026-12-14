"""Suggest single-generator algebraic link witnesses. No decisions here.

Nothing from the approximate iteration enters the proof. certify.verify
checks every row on the original full set of edges.
"""
from itertools import combinations

from flint import fmpz_mat
import mpmath as mp
import numpy as np
from scipy.linalg import qr
import sympy as sp

from certify import C


def system(fans, start):
    # Tentatively share indistinguishable scaled cosines to aid iteration.
    scale = [1.] * len(start)
    for w, edges in fans:
        for i, e in enumerate(edges):
            if (w[i] == '4') != (w[i-1] == '4'):
                scale[e] = 3**0.5
    approx, indices = [], []
    for a, b in zip(scale, start):
        t = a*b
        if all(abs(t-s) > 3e-5 for s in approx):
            approx.append(t)
        indices.append(next(i for i, s in enumerate(approx) if abs(t-s) <= 3e-5))
    x = sp.symbols('x:' + str(len(approx)))
    equations, seen = set(), set()
    for u, t in zip(x, approx):
        if abs(9*t-round(9*t)) < 9e-5:
            equations.add(9*u-round(9*t))
        elif abs(9*t*t-round(9*t*t)) < 9e-5:
            equations.add(9*u**2-round(9*t*t))
    for w, edges in fans:
        h = tuple(indices[k] for k in edges)
        n = len(w)
        w, h = min((w[r:]+w[:r], h[r:]+h[:r]) for r in range(n))
        if (w, h) in seen:
            continue
        seen.add((w,h))
        G = sp.eye(n)*4
        for j, c in enumerate(w):
            G[j,(j+1)%n] = G[(j+1)%n,j] = 2*C[c]
        for j, c in enumerate(w):
            k, p = (j+1)%n, j-1
            d = C[w[p]]*C[c] - (3,2,4)[(w[p]=='4')+(c=='4')]*x[h[j]]
            if G[p,k]:
                equations.add(sp.expand(G[p,k]-d))
            else:
                G[p,k] = G[k,p] = d
        for part in combinations(range(n),4):
            equations.add(sp.expand(G.extract(part,part).det(method='berkowitz')))
    eq = sorted(equations-{0}, key=str)
    # Pick a square subsystem. Omitted equations are checked exactly later.
    jac = sp.Matrix(eq).jacobian(x)
    at_start = np.array(jac.subs(dict(zip(x,approx))), dtype=float)
    _, _, pivots = qr(at_start.T, pivoting=True)
    chosen = [eq[k] for k in pivots[:len(x)]]
    return sp.lambdify(x, chosen, "mpmath"), approx, indices


def relation(numbers, digits):
    """An LLL guess for a short integer relation."""
    n = len(numbers)
    B = mp.mpf(10)**digits
    matrix = fmpz_mat([[int(i == j) for j in range(n)] + [int(mp.nint(B*t))]
                       for i, t in enumerate(numbers)])
    A = matrix.lll()
    coeff = [int(A[0,j]) for j in range(n)]
    if coeff[-1] and max(map(abs, coeff))**(n+1) < 10**(digits-5):
        return coeff


def encode(y, digits, limit, indices):
    # A generator can be an entry, or a combination of two entries
    # spanning different quadratic fields.
    generators = y + [(a+b)/2 for a, b in combinations(y,2)]
    for x in generators:
        for n in range(1, limit+1):
            powers = [x**i for i in range(n)]
            h = relation(powers + [x**n], min(30*(n+1), digits))
            if h:
                break
        if not h:
            continue
        rows = []
        for t in y:
            coeff = relation(powers + [-t], min(55*(n+1), digits))
            if not coeff:
                break
            rows.append(coeff)
        else:
            k = int(mp.floor(x*10**70))
            return dict(polynomial=h, interval=[str(k-1),str(k+2)],
                        values=[rows[i] for i in indices])


def suggest(fans, start):
    f, approx, indices = system(fans, start)
    for dps, limit in [(160, 6), (1000, 18)]:
        with mp.workdps(dps):
            y = list(mp.findroot(f, approx, maxsteps=15, multidimensional=True))
            cert = encode(y, dps-35, limit, indices)
            if cert:
                return cert
    raise ValueError("no suggested algebraic witness")
