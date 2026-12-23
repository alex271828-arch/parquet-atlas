"""An interval exclusion around a collapsing pair of trilaterations.

The two equilateral triangles ABC and ABD share AB. On one side we require
the square ACLX and triangles ADX, DXK, DRK, XKP, XLP. On the other side
exchange (A,B), (C,D), (X,Y), (L,R), (K,K'), (P,P'). The remaining data
on each side are a triangle KRQ with |P-Q|² in {1,2}. The first side also
requires either Q=P' with PP' an edge or the edge QP'. No other global
assumptions on the map enter except unit regular faces and proper embedding.

All numerical sign tests below are on Arb enclosures. A failed test yields
no exclusion. The only singular division, by the separation of K and L,
is removed algebraically before interval evaluation.
"""

from collections import defaultdict
from functools import lru_cache
from itertools import permutations, product

from flint import arb, ctx


def _patches(faces):
    triangles = defaultdict(set)
    squares = defaultdict(list)
    edges, diagonals = set(), set()
    for face in faces:
        for i in range(len(face)):
            a, b = face[i - 1], face[i]
            edges.update(((a, b), (b, a)))
            if len(face) == 3:
                triangles[a, b].add(face[i - 2])
                triangles[b, a].add(face[i - 2])
            if len(face) == 4:
                x, corner_l = face[i - 2], face[i - 3]
                squares[a, b].append((x, corner_l))
                squares[b, a].append((corner_l, x))
                diagonals.add((a, corner_l))

    def tips(d, x, corner_l, r):
        for k in triangles[d, x] & triangles[d, r]:
            for p in triangles[x, k] & triangles[x, corner_l]:
                for q in triangles[k, r]:
                    if (p, q) in edges or (p, q) in diagonals:
                        yield k, p, q, int((p, q) in edges)

    for (a, b), cd in list(triangles.items()):
        for c, d in permutations(cd, 2):
            for (x, corner_l), (y, r) in product(squares[a, c], squares[b, d]):
                if x not in triangles[a, d] or y not in triangles[b, c]:
                    continue
                for left, right in product(tips(d, x, corner_l, r), tips(c, y, r, corner_l)):
                    k, p, q, edge = left
                    kk, pp, _, other = right
                    if len({a, b, c, d, x, y, corner_l, r, k, kk, p, pp}) != 12:
                        continue
                    if (q == pp and edge) or (q != pp and (q, pp) in edges):
                        yield min(c, d), max(c, d), edge, other, q == pp


def _need(test):
    if not test:
        raise ArithmeticError("inconclusive tangency enclosure")


def _root(t):
    _need(t > 0)
    return t.sqrt()


def _add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def _sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def _mul(a, t):
    return tuple(x * t for x in a)


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _solve(a, b, c, i, j, k):
    """Vector with the three prescribed dot products."""
    bc, ca, ab = _cross(b, c), _cross(c, a), _cross(a, b)
    det = _dot(a, bc)
    _need(det.is_finite() and not det.contains(0))
    return tuple((i * x + j * y + k * z) / det for x, y, z in zip(bc, ca, ab))


def _coeff(v, a, b, c):
    return _solve(*zip(a, b, c), *v)


def _star(B, C, D, z):
    """Local origin A. Unit X has X.C=0 and X.D=1/2, z=C.D."""
    gram = 1 - z * z
    foot = _mul(_sub(D, _mul(C, z)), arb(1) / (2 * gram))
    step = _mul(_cross(C, D), _root(gram - arb(1) / 4) / gram)
    # The plus lift makes the relative interiors of triangle ABD and
    # square ACLX intersect near A: X + (-j)C = iB + kD.
    i, j, k = _coeff(_add(foot, step), B, C, D)
    _need(i > 0 and j < 0 and k > 0)
    X = _sub(foot, step)
    x = _sub(X, D)
    # Put w=1/2-z. Then x+B=w*u, even at w=0, by uniqueness in
    # this linear system: x.D=-1/2, x.C=-z, and |x|=|B|=1.
    u = _solve(D, C, _sub(x, B), 0, 1, 0)
    return B, C, D, X, x, u


def _wing(left, right, s, edge, direct):
    B, C, D, X, x, u = left
    r, v = right[3], right[5]  # r=R-D=Y-B, r-C=w*v
    gamma = _dot(u, r) - _dot(B, v)
    _need(gamma > 0)
    # K-D has unit norm and dot 1/2 with each of x and r. For c=x.r,
    # its foot is (x+r)/(2(1+c)) and height²=(c+1/2)/(1+c).
    # c+1/2=w*gamma. Thus w<0 is impossible and w=0 forces K=L.
    c = _dot(x, r)
    _need(c > -1 and c < 1)
    if s is None:
        return

    # w=s²>0. The foot minus (L-D) equals w*m. Consequently the
    # following are both possible normals n=(K-L)/s, without division
    # by a vanishing quantity. The endpoint s=0 is only a limit here.
    m = _mul(_sub(v, _mul(_add(x, C), 2 * gamma)), arb(1) / (2 * (1 + c)))
    step = _mul(_cross(r, x), _root(gamma / ((1 + c) * (1 - c * c))))
    neg = _sub(_mul(m, s), step)
    a, b = _mul(X, -1), _mul(x, -1)  # A-X, D-X
    i, j, k = _coeff(neg, a, b, C)
    # K-X=C+s*n. For this sign the open sectors DXK and LXA
    # intersect because (K-X) + (-s*j)b = (s*i)a + (1+s*k)C.
    _need(i > 0 and j < 0 and 1 + s * k > 0)
    n = _add(_mul(m, s), step)
    K = _add(_add(X, C), _mul(n, s))
    R = _add(D, r)

    # p=P-X has norm one, p.C=1/2, p.n=0. Project C to n-perp
    # using C.n= -s*|n|²/2, from |K-X|=|L-X|=1.
    nn = _dot(n, n)
    gram = 1 - s * s * nn / 4
    foot = _mul(_add(C, _mul(n, s / 2)), arb(1) / (2 * gram))
    step = _mul(_cross(C, n), _root(gram - arb(1) / 4) / (gram * _root(nn)))
    # q=Q-K is unit with q.(R-K)=1/2, q.(P-K)=edge/2.
    # The minus lift violates Cauchy-Schwarz for their sum.
    bad = _add(X, _sub(foot, step))
    total = _add(_sub(R, K), _sub(bad, K))
    _need(4 * _dot(total, total) < (1 + edge) ** 2)
    P = _add(X, _add(foot, step))
    if not direct:
        return K, R, P, None
    # U=(P-D)/s, obtained without dividing by s: b.C=z, b.n=s,
    # since b.(K-X)=1/2. Also |P-X|=|D-X|.
    U = _solve(n, C, _add(_sub(P, X), b), -1, s, 0)
    return K, R, P, U


def _check(s, w, edge, other, direct):
    # Up to reflection these are all possible triangles ABC, ABD.
    # Both local frames used below have the same orientation.
    zero, half = arb(0), arb(1) / 2
    z = half - w
    h = arb(3).sqrt() / 2
    y = (z - half * half) / h
    B = (arb(1), zero, zero)
    C = (half, h, zero)
    D = (half, y, _root(3 * half * half - y * y))
    left = _star(B, C, D, z)
    right = _star(_mul(B, -1), _sub(D, B), _sub(C, B), z)
    first = _wing(left, right, s, edge, direct)
    if s is None:
        return
    K, R, P, U = first
    _, _, local, V = _wing(right, left, s, other, direct)
    PP = _add(B, local)
    if direct:
        # P'=Q, |P-P'|=1. Use (|P-P'|²-1)/s with |D-C|²=1+2s².
        residual = 2 * s + _dot(_sub(U, V), _add(_sub(P, PP), _sub(D, C)))
        _need(residual.is_finite() and not residual.contains(0))
    else:
        # QP' is an edge. The three required dot products determine
        # q=Q-K uniquely, and it cannot have unit norm.
        t = _sub(PP, K)
        q = _solve(_sub(R, K), _sub(P, K), t, half, edge * half, _dot(t, t) / 2)
        norm2 = _dot(q, q)
        _need(norm2.is_finite() and not norm2.contains(1))


@lru_cache(None)
def _bound(edge, other, direct):
    with ctx.workprec(128):
        for bits in range(5, 12):
            radius = arb(1) / (1 << bits)
            try:
                _check(None, (-radius * radius).union(arb(0)), edge, other, direct)
                for i in range(8):
                    lo, hi = i * radius / 8, (i + 1) * radius / 8
                    _check(lo.union(hi), (lo * lo).union(hi * hi), edge, other, direct)
            except ArithmeticError:
                continue
            return 2.0 ** (1 - 2 * bits)
    return None


def exclusions(faces):
    """Return (C, D, lo, hi) for closed exclusions lo <= |C-D|² <= hi.

    Endpoints are exactly representable dyadic floats. Since |C-D|²=1+2w,
    the covered range -radius² <= w <= radius² gives this symmetric band.
    """
    bands = {}
    for c, d, edge, other, direct in sorted(set(_patches(faces))):
        delta = _bound(edge, other, direct)
        if delta is not None:
            bands[c, d] = max(delta, bands.get((c, d), 0))
    return [(c, d, 1 - delta, 1 + delta) for (c, d), delta in bands.items()]
