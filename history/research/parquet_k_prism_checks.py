"""Exact rim-angle comparisons for the prism-like belts of K."""
from itertools import product

from parquet_face_domains import canonical_face, get_catalogue
from parquet_layer_links import angle
from parquet_mixed_chains import REAL, tri_cos, trig
from parquet_pentagon_bounds import FACE as P, RETIRED as BEFORE_P


def prism_checks():
    catalogue = get_catalogue(BEFORE_P | {canonical_face(P)})
    # With two rectangular sectors already present, at most two further
    # facets remain. A nonhorizontal split requires their sum > rim angle.
    folds = {}
    for f in (6, 12):
        folds[f] = [tri_cos(f, a, b, True) for a, b in product((3, 4, 5), repeat=2)
                    if angle(f) < angle(a) + angle(b) < 1]
    assert all(x != y for x, y in product(folds[6], folds[12]))

    # For a taper on the crown, compare the remaining angular gap with
    # its adjacent possible sector labels. Zero in the table means <60°.
    bounds = {(3, 3): (10, 11), (3, 6): (3, 4), (3, 12): (0, 3),
              (5, 5): (4, 5)}
    half = REAL(1)/2
    ge = -half*half - (REAL(3)/8).sqrt()
    gn = REAL(3).sqrt()/4 - (REAL(1)/8).sqrt()
    checked = []
    for a, b in ((3, 5), (5, 3)):
        c = tri_cos(12, a, b, True)
        s = (1-c*c).sqrt()
        for j in sorted(catalogue.neighbors(a)):
            co, si = trig(j, True)
            gap = ge*co + (gn*c - half*s)*si
            lo, hi = bounds[a, j]
            assert REAL.gt(gap, trig(hi, True)[0])
            assert lo == 0 or REAL.lt(gap, trig(lo, True)[0])
            budget = 2 - angle(3) - angle(4) - angle(j)
            for p, q in product((3, 4, 5), repeat=2):
                if angle(p) + angle(q) < budget:
                    assert (p, q) == (3, 3) and lo >= 6
            checked.append({'eave': (a, b), 'crown_sector': j, 'gap_between_labels': (lo, hi)})
    assert len(checked) == len(bounds)
    words = [w for w in catalogue.edge_words(12, 6) if w[:4] == (12, 6, 6, 12)]
    assert set(words) == {(12, 6, 6, 12, 4, 4), (12, 6, 6, 12, 12, 3, 12)}
    return {'tilted_crown_link_checks': checked, 'upper_face_readings': words}
