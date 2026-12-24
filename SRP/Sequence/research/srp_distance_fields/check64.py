"""Exact field degrees for 4.[64].2, using Table 5 of the SRP paper.

Uses python-flint. No recognition of floating-point approximations is needed.
The only input beyond the equations is the rational cube from Table 5.

Write a,b,c,d,e,f,g,h,i for t_0,...,t_8. The AF, AC, CF equations give
    b^2 = B = 3/4+g-g^2,  h^2+i^2 = B,  bi = I = B-1/2.
Consequently v = B h^2 - B + 1/4 = 0. From AB and BC,
    e^2+f^2 = B+2fg-g,   2ei = 2B-g-h-1/2+(2g-1)f.
Thus e/b = E/V, where V=2I. Substitute this into AB to get u=0.

Write t=(a-e)/b. The equation BI gives q = B t^2+f^2-1=0.
Subtract EI from BE and from CE respectively to obtain
    a/b = A/V,   d/b = A/V - 1/(2Bt),
    (1-2h)c = a^2-B-2d(a-i),   c=N/H.
Finally EI gives 4(1-f^2)(c^2-c-3/4)+1 = 0, i.e. p=0.
The isolating cube has b, a-e, 1-2h, V, 1-f^2 all nonzero.

The elimination gives an irreducible polynomial for g. Linear
pseudo-remainders then recover h, f, t successively over Q(g). Thus
all x and z coordinates and all y coordinates divided by b lie in
Q(g). As b^2 lies there too, so do all squared distances. Conversely
AK^2=AF^2+2g=1+2g. Hence Q(g)=Q(AK^2) is the squared-distance field.
The last two univariate factorizations give the degree of the length
AK and the degree of b in this particular frame.
"""

from flint import fmpq as Q, fmpq_mpoly_ctx


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def linear_coefficient(P, L, k):
    """Coefficient of X in the pseudo-remainder of P modulo L in X."""

    def coeff(poly, j):
        return ctx.from_dict(
            {m[:k] + (0,) + m[k + 1 :]: c for m, c in poly.terms() if m[k] == j}
        )

    check(L.degrees()[k] == 2, "Expected a quadratic")
    a = coeff(L, 2)
    while P.degrees()[k] >= 2:
        j = P.degrees()[k]
        P = a * P - coeff(P, j) * ctx.gen(k) ** (j - 2) * L
    return coeff(P, 1)


def possible(F):
    """Exact translated coefficient bound on |g-1.150528| <= 10^-6."""
    r = Q(1, 10**6)
    translated = F.compose(1150528 * r + g, h, f, t)
    return (
        sum(abs(c) * r**j * (-1 if j else 1) for (j, _, _, _), c in translated.terms())
        <= 0
    )


def degree(F):
    factors = F.factor()[1]
    check(len(factors) == 1 and factors[0][1] == 1, "Expected irreducible polynomial")
    return int(F.total_degree())


ctx = fmpq_mpoly_ctx.get(("g", "h", "f", "t"))
g, h, f, t = ctx.gens()
B = Q(3, 4) + g - g * g
I = B - Q(1, 2)
V = 2 * I
E = 2 * B - g - h - Q(1, 2) + (2 * g - 1) * f
A = E + t * V
N = (B * A * A - B * V * V) * B * t - (2 * B * t * A - V) * (B * A - I * V)
H = B * t * V * V * (1 - 2 * h)
p = (1 - f * f) * (4 * N * N - 4 * N * H - 3 * H * H) + H * H
q = B * t * t + f * f - 1
u = B * E * E + (f * f - B - 2 * f * g + g) * V * V
v = B * h * h - B + Q(1, 4)


def verify():
    P = p.resultant(q, 3)
    R = P.resultant(u, 2)
    Z = R.resultant(v, 1)
    # At the certified real solution, p=q=u=v=P=R=Z=0.
    candidates = [F for F, _ in Z.factor()[1] if possible(F)]
    check(len(candidates) == 1, "The box must select one rational irreducible factor")
    M = candidates[0]

    # At each step the pseudo-remainder vanishes. Its linear coefficient
    # cannot vanish at the root, as the indicated elimination would then
    # have the irreducible factor M. This proves rational recoverability.
    Dh = linear_coefficient(R, v, 1)
    Df = linear_coefficient(P, u, 2)
    Dt = linear_coefficient(p, q, 3)
    for D in (Dh, Df.resultant(v, 1), Dt.resultant(u, 2).resultant(v, 1)):
        check(D.gcd(M).is_one(), "Vanishing linear coefficient")

    return {
        "squared_distances": degree(M),
        "length_AK": degree(M.compose((g * g - 1) * Q(1, 2), h, f, t)),
        "coordinates": degree(M.resultant(h * h - B, 0)),
    }


if __name__ == "__main__":
    print(verify())
