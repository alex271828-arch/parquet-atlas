from flint import arb as A, arb_series as S, ctx

ctx.prec = 128
ctx.cap = 3
T = A.pi() / 180
c = lambda a: (a * T).cos()
s = lambda a: (a * T).sin()
deg = lambda z: z.acos() / T
f = s(60)
b = c(108)
d = s(108)
X = deg(A(5).sqrt() / 3)
Y = deg((1 - b) / (2 * d * f))
z = lambda x: b / 2 - d * f * c(x)
U = lambda x: (1 - 3 * c(x)) / 4


def L(x, y):
    return (1 - 3 * (c(x) + c(y) + c(x) * c(y)) + 6 * s(x) * s(y)) / 8


def H(x, y):
    return b * U(y) - d * f * c(x) * (1 + c(y)) / 2 + d * f * s(x) * s(y)


def phi(p, h):
    v = H(p, h)
    return (
        v / 2
        - f / d * c(y) * (U(h) - b * v)
        + f * f * s(y) * (s(p) * (1 + c(h)) / 2 + c(p) * s(h))
    )


def psi(m, w, k):
    h = H(m, w)
    deriv = (d * f * c(m) / 2 + 3 * b / 4) * s(w) + d * f * s(m) * c(w)
    return h - z(m) + (1 - c(k)) * (z(m) - h / 2) + s(k) * deriv


def diag(a, v, t):
    return deg((t - c(a) * v) / (s(a) * (1 - v * v).sqrt()))


def sides(r):
    v = -A(1) / 4 - 3 * c(r) / 4
    p = 180 - diag(120, v, A(".5")) - diag(108, v, A(".5"))
    k = 180 - diag(60, v, -A(".5")) - diag(60, v, b)
    return p, k


v = -A(1) / 4 - 3 * c(X) / 4
y = 180 - diag(60, v, -A(".5")) - diag(108, v, A(".5"))


def calc(m):
    v = z(m)
    l = 180 - diag(60, v, b) - diag(120, v, A(".5"))
    h = deg((-1 - 4 * v) / 3)
    r = X - 7 * (l - X) / 10
    p, k = sides(r)
    D = L(r, l)
    w = 180 - diag(60, D, U(l)) - diag(60, D, A(".5"))
    return phi(p, h), psi(m, w, k), l, h, r, p, k, w


def wU(r, l):
    v = L(r, l)
    return 180 - diag(60, v, U(l)) - diag(60, v, A(".5"))


def proof(f, box, dep=30):
    xs = [A(a).union(A(b)) for a, b in box]
    try:
        if f(*xs):
            return 1
    except ValueError:
        pass
    if dep <= 0:
        raise ArithmeticError(box)
    j = max(range(len(box)), key=lambda j: box[j][1] - box[j][0])
    a, b = box[j]
    mid = (a + b) / 2
    return sum(
        proof(f, box[:j] + [pair] + box[j + 1 :], dep - 1) for pair in [(a, mid), (mid, b)]
    )


def thresholds(m):
    ff, ss, l, h, r, p, k, w = calc(S([m, 1]))
    return ff[2] > 0 and ss[1] > 0 and r[0] > 28 and w[0] < 48 and k[0] < 17


if __name__ == "__main__":
    print(proof(thresholds, [(8, 16)]))
    print(proof(lambda p, h: phi(S([p, 1]), h)[1] > 0, [(37, 65), (16, 22)]))
    print(proof(lambda r, l: r + l < 83 or wU(S([r, 1]), l)[1] < 0, [(28, 42), (41, 62)]))
    print(
        proof(
            lambda a, w, k: psi(S([a, 1]), w, k)[1] > 0 and psi(a, S([w, 1]), k)[1] > 0,
            [(8, 16), (30, 48), (0, 17)],
        )
    )
    print(proof(lambda m: psi(m, calc(m)[7], S([calc(m)[6], 1]))[1] > 0, [(9.9, 16)]))
if __name__ == "__main__":
    assert sides(calc(8)[3])[0] < 65
    assert calc(8)[2] < 62 and calc(8)[3] > 16
    assert 2 * X > 83
    for B in [A(8), A(80)]:
        assert -b * (1 + 3 * c(94)) / 4 + d * f * c(B) * (1 - c(94)) / 2 + d * f * s(B) * s(
            94
        ) > A(".5")
