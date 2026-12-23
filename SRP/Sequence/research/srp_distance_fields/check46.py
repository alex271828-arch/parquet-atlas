"""Four isolated entries for 4.[46]. Table 5 letters are used here.

Put h=1/2, B,C=(h,+/-h,0), D,F=(-h,+/-h,0), A=(0,0,-1/sqrt(2)).
Set E,K=(+/-x,0,z), H,I=(h,+/-S,uz), G,J=(-h,+/-S,uz),
M,O=(+/-m,0,vz), L=(0,a,bz), N=(0,c,dz). With P=a+c set
   Z=z^2, w=P^2, am=a-c, bp=b+d, k=(b-d)/P.
All of Z,w,am,bp,k,m,S,u,v are rational polynomials in x of degree <20.
LLL proposes these identities. Verify the defining unit distances modulo
the irreducible polynomial of x, then rotate back into each isolating
box to identify the realization. The last four polynomial tests are
sums and differences of the equations for GL, IN and LM, MN.

By polarization with the two unit axes BD and BC, the distance field
contains x and P. The dot product of E and A gives z sqrt(2), using
the square centre as origin. Conversely all squared distances are in
Q(x,P,z sqrt(2)). The three nonsquare tests give degree 4 over Q(x).
The final tests show that AL has degree 160 and that the determinant
of the three edges from A to B, C and D lies outside this field.
"""

from flint import ctx, arb, arb_mat, fmpq, fmpq_mat, fmpz_mat, fmpz_poly
from recover_parameters import _polynomials
from flint import fmpq_poly as Q
import sympy as sp


def rat(a):
    return Q([fmpq(c, -int(a[-1])) for c in a[:-1]])


def evaluate(p, x):
    return sum((arb(p[i]) * x**i for i in range(p.degree() + 1)), arb(0))


def check(x):
    if not x:
        raise ArithmeticError("not certified")


def ns(F, p):
    # At a simple linear root mod an odd prime, the corresponding
    # p-adic embedding takes a square unit to a square residue.
    for l in sp.primerange(3, 1200):
        if int(p.denom()) % l == 0:
            continue
        for a in range(l):
            if (
                F(a) % l == 0
                and F.derivative()(a) % l
                and pow(int(p.numer()(a)) * int(p.denom()), (l - 1) // 2, l) == l - 1
            ):
                return l, a
    raise ArithmeticError("no witness")


def newt(tab, name, bits=3500):
    c = tab[name]["constants"][0]
    f, jac = _polynomials(tuple(c["names"]), tuple(c["equations"]))
    ctx.prec = bits + 200
    vals = [arb(fmpq(x)) for x in c["center"]]
    for i in range(bits.bit_length() - 2):
        dv = arb_mat(jac(*vals)).solve(arb_mat([[y] for y in f(*vals)]))
        vals = [(v - dv[j, 0]).mid() for j, v in enumerate(vals)]
    return vals


def rel(v, bits):
    M = fmpz_mat(
        [
            [int(i == j) for j in range(len(v))]
            + [int((x * 2**bits).mid().floor().unique_fmpz())]
            for i, x in enumerate(v)
        ]
    )
    a = M.lll().tolist()[0]
    return a[:-1], max(abs(int(c)).bit_length() for c in a)


def oriented(tab, name, bits):
    t = newt(tab, name, bits)
    r = arb(2).sqrt()
    q = arb(3).sqrt()
    s = t[2].sgn()

    def actual(i):
        return (t[i] * r + t[i + 1] * s) / q - r / 2, (t[i] - t[i + 1] * s * r) / q

    u, S = actual(3)
    z, _ = actual(8)
    v, _ = actual(15)
    b, a = actual(10)
    d, c = actual(12)
    return dict(
        x=-t[7],
        m=-t[14],
        S=S,
        u=u / z,
        v=v / z,
        Z=z * z,
        ap=a + c,
        am=a - c,
        bp=(b + d) / z,
        bm=(b - d) / z,
        A=z * r,
    )


def check_extrema(f, Z, w, am, bp, k):
    """In the basis 1, P, T, PT with T = z sqrt(2), test AL^2 and 2."""
    # AL^2 = a^2 + Z b^2 + 1/2 + b T with 2a = am + P, 2b = bp + kP.
    coeffs = [c % f for c in (
        fmpq(1, 2) + (am**2 + w + Z * (bp**2 + k**2 * w)) / 4,
        (am + Z * bp * k) / 2, bp / 2, k / 2,
    )]
    squares = (Q([1]), w, 2 * Z, 2 * Z * w % f)
    power = (Q([1]), Q(), Q(), Q())
    rows = []
    for _ in range(80):
        rows.append([a[i] for a in power for i in range(20)])
        # XOR selects the product basis element. Common factors square.
        power = tuple(
            sum((power[i] * coeffs[j ^ i] * squares[i & (j ^ i)]
                 for i in range(4)), Q()) % f
            for j in range(4)
        )
    check(fmpq_mat(rows).rank() == 80)

    # These simple roots of f(x), P^2-w(x), T^2-2Z(x) lift successively.
    for prime, x, P, T in ((73, 1, 32, 1), (101, 65, 45, 8)):
        def mod(a):
            return int(a.numer()(x)) * pow(int(a.denom()), -1, prime) % prime

        check(mod(f) == 0 and mod(f.derivative()) != 0)
        check(mod(w) == P**2 % prime and mod(2 * Z) == T**2 % prime)
        if prime == 73:
            residue = sum(mod(c) * b for c, b in zip(coeffs, (1, P, T, P*T))) % prime
            check(residue == 30 and pow(residue, 36, 73) == 72)
        else:
            check(pow(2, 50, 101) == 100)


def verify46(tab):
    results = {}
    vals = oriented(tab, "4.[46].2", 3250)
    X = vals["x"]
    pw = [X**j for j in range(21)]
    F = fmpz_poly(rel(pw, 2500)[0])
    check(F.degree() == 20 and F.factor()[1] == [(F if F[20] > 0 else -F, 1)])
    vals["bm"] /= vals["ap"]
    vals["ap"] **= 2
    f = Q(F)

    def inF(y):
        return rat(rel(pw[:20] + [y], 2730)[0])

    m, S, u, v, am, w, bp, k = map(
        inF, [vals[s] for s in ("m", "S", "u", "v", "am", "ap", "bp", "bm")]
    )
    x = Q([0, 1])
    h = fmpq(1, 2)
    Z = 3 * h * h - (x - h) ** 2
    for p in (
        (S - h) ** 2 + Z * u**2 - 1,
        (x - h) ** 2 + S**2 + Z * (1 - u) ** 2 - 1,
        (x - m) ** 2 + Z * (1 - v) ** 2 - 1,
        (m - h) ** 2 + S**2 + Z * (u - v) ** 2 - 1,
        am**2 + Z * k**2 * w - 1,
        (am - 2 * S) ** 2 + w + Z * ((bp - 2 * u) ** 2 + k**2 * w) - 3,
        (am - 2 * S) + Z * (bp - 2 * u) * k,
        am**2 + w + Z * ((bp - 2 * v) ** 2 + k**2 * w) + 4 * m**2 - 4,
        am + Z * (bp - 2 * v) * k,
    ):
        check((p % f).is_zero())
    for rad in (2 * Z, w, 2 * Z * w):
        ns(F, rad % f)
    check_extrema(f, Z, w, am, bp, k)
    ctx.prec = 500
    for idx, sgn, sz, sa in [
        (2, -1, 1, -1),
        (5, -1, -1, -1),
        (8, 1, 1, 1),
        (10, -1, -1, 1),
    ]:
        a0 = 10828 if idx in [2, 5] else 306
        lo, hi = fmpq(a0, 10000), fmpq(a0 + 1, 10000)
        check(f(lo) * f(hi) < 0)
        for _ in range(360):
            mid = (lo + hi) / 2
            if f(mid) * f(lo) < 0:
                hi = mid
            else:
                lo = mid
        xx = arb(lo, hi - lo)
        mm, ss, uu, vv, aa, ww, bb, kk, zz = [
            evaluate(t, xx) for t in (m, S, u, v, am, w, bp, k, Z)
        ]
        z = sz * zz.sqrt()
        ap = sa * ww.sqrt()
        r = arb(2).sqrt()
        q = arb(3).sqrt()

        def yz(H, d):
            D = d * z + 1 / r
            return [(H + r * D) / q, sgn * (D - r * H) / q]

        T = (
            [q / 2, 1 / (2 * q), sgn * r / q]
            + yz(ss, uu)
            + yz(-ss, uu)
            + [-xx]
            + yz(0, 1)
            + yz((aa + ap) / 2, (bb + kk * ap) / 2)
            + yz((ap - aa) / 2, (bb - kk * ap) / 2)
            + [-mm]
            + yz(0, vv)
        )
        c = tab[f"4.[46].{idx}"]["constants"][0]
        check(len(T) == len(c["center"]) == 17)
        check(
            all(
                abs(t - arb(fmpq(y))) < arb(fmpq(c["radius"]))
                for t, y in zip(T, c["center"])
            )
        )
        results[f"4.[46].{idx}"] = 4 * F.degree()
    return results
