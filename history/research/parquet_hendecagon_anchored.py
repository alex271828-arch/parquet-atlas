"""Certify the angular belt enumeration at the equiangular hendecagon.

The equality and open-endpoint tests are in the real algebraic numbers.
Strict angle-gap tests use outward-rounded Arb intervals. Run with the
project's python3.10 and python-flint. Angles in labels are interior angles.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product

from flint import arb, ctx

from parquet_mixed_chains import REAL, quad_step, tri_cos, trig


N = 11
LABELS = (*range(3, 13), 16, 20)
TRIPLES = ((3, 3, 3), *sorted(set(permutations((3, 3, 4)))))


def different_ends_allowed(a, b):
    return a == b or {a, b} == {3, 6}


def strict_link(labels):
    angles = [1 - Fraction(2, k) for k in labels]
    return 2 * max(angles) < sum(angles) < 2


def exact_fold_range(triple):
    """Necessary strict bounds on the fold cosine at the left base ray."""
    (ca, sa), (cb, sb), (cc, sc) = [trig(k, True) for k in triple]
    cf, sf = trig(N, True)
    lower = (cb * cc - sb * sc - cf * ca) / (sf * sa)
    upper = (cc - cf * (ca * cb - sa * sb)) / (sf * (sa * cb + ca * sb))
    return lower, upper


def check_anchors():
    pairs = [(a, b) for a, b in product(LABELS, repeat=2) if strict_link((N, a, b))]
    triples = {t for t in product(LABELS, repeat=3) if strict_link((N, *t))}
    assert triples == set(TRIPLES)
    assert len(pairs) == 23
    assert not strict_link((N, 3, 3, 3, 3)) and 1 - Fraction(2, N) + 4 * Fraction(1, 3) > 2
    cosines = {p: tri_cos(N, *p, True) for p in pairs}
    mixed_transitions = {
        (l, r) for l, r in combinations(pairs, 2) if different_ends_allowed(l[0], r[0])
        and cosines[l] == cosines[r]
    }
    assert mixed_transitions == {((3, 11), (6, 4))}
    windows = {t: exact_fold_range(t) for t in triples}
    anchored_transitions = {
        (p, t) for p in pairs for t, (lo, hi) in windows.items()
        if different_ends_allowed(p[0], t[0])
        and REAL.gt(cosines[p], lo) and REAL.gt(hi, cosines[p])
    }
    assert anchored_transitions == {((3, 11), (3, 4, 3)), ((6, 4), (3, 4, 3))}
    for t in ((3, 3, 4), (3, 4, 3)):
        assert REAL.gt(windows[(3, 3, 3)][0], windows[t][1])


def check_fixed_link():
    cf, sf = trig(N, False)
    c3, s3 = trig(3, False)
    half = arb(1) / 2
    # At the symmetric 3,4,3 link, e is the dot product of opposite rays.
    e = half - (1 - cf).sqrt()
    x = (e - cf * c3) / (sf * s3)
    y = (1 - x * x).sqrt()
    anchor = tri_cos(N, 3, 11, False)
    assert anchor > x  # The anchor has smaller fold angle.
    for t in ((3, 4, 3), (3, 3, 4)):
        assert quad_step(N, t, (x, y), False) is not None
    gm = e / s3
    out_d, _ = quad_step(N, (3, 3, 4), (x, y), False)
    gd = (sf * out_d - c3 * c3) / (s3 * s3)
    c5 = trig(5, False)[0]
    c6 = trig(6, False)[0]
    # A trapezoidal basal panel cannot end at a monomer or at a dimer.
    assert s3 * gm < cf  # 6,4; gap > alpha_11, complement < 150 degrees.
    assert -half * half + s3 * s3 * gd < -arb.cos_pi(arb(1) / 15)  # 6,3; gap > 168 degrees.
    assert half * half + s3 * s3 * gd < c5  # 6,6; gap > 108 degrees.
    # For a triangular basal panel between two monomers, the gap exceeds 108.
    assert (-s3 * gm) ** 2 > (1 - c5) / 2
    # Between two dimers, the middle-panel sectors at its apex are 3 or 6.
    # If both are 3, the gap exceeds the largest sector sum below 180 degrees.
    assert (half * half - s3 * s3 * gd) ** 2 > (1 + arb.cos_pi(arb(1) / 15)) / 2
    # If one is 3 and one 6, the squared chord exceeds that for 108 degrees.
    assert s3 * s3 + arb(9) / 4 * gd * gd > 2 - 2 * c5
    # If both are 6, only the exact trivalent hinge could close their rays.
    assert gd < (c6 - c3 * c6) / (s3 * s3)


def bracelet(word):
    return min(w[j:] + w[:j] for w in (word, word[::-1]) for j in range(len(w)))


def check_cycles():
    matchings = [w for w in product((0, 1), repeat=N)
                 if all(not (w[j] and w[(j + 1) % N]) for j in range(N))]
    bracelets = {bracelet(w) for w in matchings}
    counts = Counter(map(sum, bracelets))
    assert [counts[d] for d in range(6)] == [1, 1, 4, 5, 4, 1]
    assert len(matchings) == 199 and len(bracelets) == 16
    print("Dimer counts 0 to 5, up to reflection and rotation:",
          " ".join(str(counts[d]) for d in range(6)))


if __name__ == "__main__":
    ctx.prec = 120
    check_anchors()
    check_fixed_link()
    check_cycles()
    print("Certified the anchor classification, the fixed folds and all 16 outer obstructions.")
