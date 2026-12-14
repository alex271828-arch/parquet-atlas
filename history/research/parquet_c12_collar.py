"""Exact direction and seam checks for the (3,6) collar of pass 12."""
from itertools import combinations_with_replacement, product

from parquet_face_domains import canonical_face
from parquet_gj_angle_checks import angle, between, c, fold_cosine
from parquet_mixed_chains import REAL
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT


LABELS = (3, 4, 5, 6, 8, 10, 12)
Z = (3, 3, 6, 6)
A = (3, 6, 3, 6)


def split_fans(lower, upper):
    """Strict section-angle and curvature inequalities, measured in units of pi."""
    return [f for n in range(2, 6) for f in combinations_with_replacement(LABELS, n)
            if lower < sum(map(angle, f)) < upper]


def check():
    half = REAL(1) / 2
    H = fold_cosine(12, 6, 3)
    gap_chord = REAL(3)/4 + (half + 2*c(12))**2
    seams = {k: [REAL.cmp(fold_cosine(6,a,b), H) for a,b in ((3,k),(k,3))]
             for k in (4,5)}
    checks = {
        'unequal edge fold cosines on the base':
            H == -fold_cosine(12,3,6) and REAL.gt(H, 0),
        'two obtuse corners at the end of a slant give a gap between 108 and 120 degrees':
            between(c(6), c(12)+half, c(5)),
        'triangle flanked by two obtuse corners forces incompatible opposite sectors':
            fold_cosine(3,6,12) != fold_cosine(3,6,6),
        'mixed apex chord gives a gap strictly between 90 and 108 degrees':
            between(2, gap_chord, 2-2*c(5)),
        'split continuing fans at triangle apices and trapezoid ends':
            split_fans(angle(6),1)==[(3,4),(3,5)] and split_fans(angle(12),1)==[(3,5)],
        'no 6/12 transition at a 3 edge':
            between(fold_cosine(6,3,5), fold_cosine(12,3,5), fold_cosine(6,3,4)),
        'no 6/12 transition at a 5 edge':
            fold_cosine(6,5,3) != fold_cosine(12,5,3),
        'a hexagonal section cannot change companion labels':
            fold_cosine(6,3,4) != fold_cosine(6,3,5),
        'hexagon cap strict seam for 4, reversed sign on 3-edge for 5':
            seams == {4:[1,1], 5:[-1,1]},
        'no further split cap above triangle apex with two rectangle corners':
            not split_fans(angle(3), 2-2*angle(4)-angle(3)),
        'no further split cap above a trapezoid end with one rectangle corner':
            not split_fans(angle(6), 2-angle(6)-angle(4)),
    }
    for description, passed in checks.items():
        if not passed:
            raise ArithmeticError(description)
    words = {(label,)*label for label in LABELS} | {Z, A}
    rows = {}
    for panels in product('TZ',repeat=3):
        # D3 acts as the full symmetric group on the three alternating panel positions.
        name = ''.join(sorted(panels))
        face = canonical_face(tuple(t for p in panels for t in ((3,) if p=='T' else (6,6))))
        value = dict(top_face=face, permitted=face in words)
        assert rows.setdefault(name, value) == value
    return dict(seed=12, fan=(3,6), ordinary=LABELS, mixed=(Z,A), checks=list(checks),
                cap_seam_signs=seams, section_fans=[(3,4),(3,5)],
                cap_panel_words=dict(sorted(rows.items())))


if __name__ == '__main__':
    record = check()
    save(OUT/'parquet-c12-collar.json',record)
    print(record['cap_seam_signs'], record['cap_panel_words'])
