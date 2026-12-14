"""Certified bounds in E3.tex using FLINT balls. Angles are in degrees."""

from m_check import A, Y, X, c, s, b, d, f, u, H, Z, T


def angle(a, b, z):
    return ((c(a) - c(b) * z) / (s(b) * (1 - z * z).sqrt())).acos() / T


def adjacent(w, t):
    p, q, r, h = w
    z = c(p) * c(h) - s(p) * s(h) * c(t)
    return 180 - angle(h, p, z) - angle(r, q, z)


def outer(a, e):
    return b / 4 - d * f * (c(a) + c(e)) / 2 - b * f * f * c(a) * c(e) + f * f * s(a) * s(e)


L = (-3 * b / (2 * d * f)).acos() / T
M = (-b / (2 * d * f)).acos() / T
y = 180 - angle(120, 60, c(144)) - angle(60, 108, c(144))


def estimates():
    assert outer(A("8.12"), L) < -u
    assert adjacent((108, 120, 60, 60), A("8.12")) > L
    assert adjacent((108, 60, 108, 60), L) < A("24.5")
    assert adjacent((108, 60, 60, 120), L) < 12
    assert outer(L, A("24.5")) > u + Z(c(A("24.5")))
    assert adjacent((60, 108, 60, 120), 70) < 6
    assert adjacent((60, 108, 120, 60), 70) < 4
    for a in [A("8.12"), 80]:
        assert H(c(a), c(70)) > u + Z(c(a))
    for a in [0, 100]:
        for e in [70, 180]:
            assert (
                -A(1) / 8 + 3 * c(a) / 8 - 3 * (1 + c(a)) * c(e) / 8 + 3 * s(a) * s(e) / 4 > b
            )
    assert c(70) > A(1) / 3
    assert Z(c(65)) < -u
    assert H(c(A("3.6")), c(70)) < -u
    assert adjacent((108, 60, 120, 60), 79) < A("3.6")
    assert adjacent((108, 60, 60, 120), 79) < A("3.6")
    for e in [A("3.6"), Y]:
        assert outer(79, e) > u + Z(c(e))
    assert 79 < M < 80
    assert Z(c(y)) < c(161)


if __name__ == "__main__":
    estimates()
    print("All three exceptional-link estimates passed.")
