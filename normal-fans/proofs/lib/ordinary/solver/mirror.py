"""Verify the one-variable mirror obstruction by interval bisection."""

from flint import arb, ctx



def sq(x):
    return x * x


def root(x):
    assert not x < 0
    # Enclose the square root of the feasible (nonnegative) part.
    return x.sqrt() if x > 0 else arb(0).union(x.upper().sqrt())


def pm(x):
    return (x, -x)


def test(h):
    Q = arb(".75") - sq(1 - h)
    S = 1 - sq(h)
    if Q < 0 or S < 0.25:
        return False
    s = root(S)
    t = 1 / (2 * s)
    r = root(1 - sq(t))
    R = Q + 0.25
    a = h / (2 * R)
    B = arb(".75") / R - sq(a)
    if B < 0:
        return False
    for q in pm(root(Q)):
        C = []
        for b in pm(root(B)):
            x, y = -a / 2 + q * b, a * q + b / 2
            if any(
                (sq(x + 0.5 + z) + sq(y - q + s - t) - 0.75).contains(0) for z in pm(r)
            ):
                C.append((x, y))
        for x, y in C:
            for u, v in C:
                if ((-x * u + y * v) * 12).contains(-9) or (
                    (-x * u + y * v) * 12
                ).contains(7):
                    return True
    return False


def mirror(l=0, d=0):
    # All of [l/2^d, (l+1)/2^d].
    h = arb((2 * l + 1, -d - 1), (1, -d - 1))
    if d < 5 or test(h):
        assert d < 40, (h, d)
        return mirror(2 * l, d + 1) + mirror(2 * l + 1, d + 1)
    return 1


if __name__ == "__main__":
    with ctx.workprec(100):
        print(mirror())
