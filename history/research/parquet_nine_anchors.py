"""Exact shared-fold checks around 9^9 in the residual parquet pass.

Run with the project's Python 3.10 and python-flint. Local corner words
are read from the incident edge, whose basal sector is their first label.
"""

from collections import Counter
from itertools import combinations, product

from parquet_hendecagon_anchored import bracelet, different_ends_allowed, strict_link
from parquet_mixed_chains import REAL, quad_step, tri_cos, trig


N = 9
LABELS = (3, 4, 5, 6, 7, 8, 9, 10, 12, 16, 20)


def fold_window(word):
    """Strict necessary bounds from the triangle inequality and extended link arc."""
    (ca, sa), (cb, sb), (cc, sc) = (trig(k, True) for k in word)
    cf, sf = trig(N, True)
    lower = (cb * cc - sb * sc - cf * ca) / (sf * sa)
    upper = (cc - cf * (ca * cb - sa * sb)) / (sf * (sa * cb + ca * sb))
    return lower, upper


def check_anchors():
    pairs = [w for w in product(LABELS, repeat=2) if strict_link((N, *w))]
    triples = [w for w in product(LABELS, repeat=3) if strict_link((N, *w))]
    assert len(pairs) == 26
    assert triples == [(3, 3, 3), (3, 3, 4), (3, 4, 3), (4, 3, 3)]
    assert (N - 2) * 3 + 4 * N > 6 * N  # alpha_N + 4 alpha_3 > 2 pi
    cosines = {w: tri_cos(N, *w, True) for w in pairs}
    windows = {w: fold_window(w) for w in triples}
    pair_matches = {
        (u, v) for u, v in combinations(pairs, 2)
        if different_ends_allowed(u[0], v[0]) and cosines[u] == cosines[v]
    }
    assert pair_matches == {((3, 9), (6, 4))}
    entries = {
        (u, v) for u in pairs for v, (lo, hi) in windows.items()
        if different_ends_allowed(u[0], v[0])
        and REAL.gt(cosines[u], lo) and REAL.gt(hi, cosines[u])
    }
    assert entries == {((3, 5), (3, 3, 3)), ((3, 8), (3, 4, 3)),
                       ((3, 9), (3, 4, 3)), ((6, 4), (3, 4, 3)),
                       ((3, 10), (3, 3, 4)), ((3, 10), (3, 4, 3))}
    mixed_quads = {
        (u, v) for u, v in combinations(triples, 2)
        if different_ends_allowed(u[0], v[0])
        and REAL.gt(windows[u][1], windows[v][0])
        and REAL.gt(windows[v][1], windows[u][0])
    }
    assert mixed_quads == {((3, 3, 4), (3, 4, 3))}
    cf, sf = trig(N, True)
    c3, s3 = trig(3, True)
    for b, neighbors in ((3, (5,)), (4, (8, 9, 10))):
        cb, _ = trig(b, True)
        dot = c3 - ((1 - cf) * (1 - cb)).sqrt()
        fixed = (dot - c3 * cf) / (s3 * sf)
        assert all(cosines[(3, k)] != fixed for k in neighbors)
        incoming = (fixed, (1 - fixed**2).sqrt())
        assert quad_step(N, (3, b, 3), incoming, True)[0] == fixed
        if b == 4:
            middle = quad_step(N, (3, 3, 4), incoming, True)
            assert middle is not None
            assert quad_step(N, (4, 3, 3), middle, True)[0] == fixed
    print('26 ordered trivalent pairs, four ordered quadrivalent triples.')
    print('Only uniform (4,4) and (5,5) rings can contain a trivalent corner.')


def count_belts():
    oriented = [w for w in product((0, 1), repeat=N)
                if all(not (w[j] and w[j - 1]) for j in range(N))]
    counts = Counter(map(sum, {bracelet(w) for w in oriented}))
    assert len(oriented) == 76 and [counts[k] for k in range(5)] == [1, 1, 3, 3, 1]
    print('Nine (3,3,4) corner bracelets by number of rectangle edges: 1, 1, 3, 3, 1.')


if __name__ == '__main__':
    check_anchors()
    count_belts()
