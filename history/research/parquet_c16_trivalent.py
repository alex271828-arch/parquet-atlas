"""Exact angular comparisons for the trivalent part of pass 16."""
import json
from itertools import combinations_with_replacement
from pathlib import Path

from parquet_gj_angle_checks import angle, between, c, fold_cosine
from parquet_mixed_chains import REAL
from parquet_z_trivalent import ORDINARY


N = 16
M = N // 2
LABELS = tuple(k for k in ORDINARY if k <= N)
OUT = Path(__file__).resolve().parents[1] / 'output' / 'parquet-c16-trivalent.json'


def split_fans(lower, upper):
    """Possible sums of at least two sectors strictly inside these bounds, in units of pi."""
    return [fan for size in range(2, 6)
            for fan in combinations_with_replacement(LABELS, size)
            if lower < sum(map(angle, fan)) < upper]


def trivalent_checks():
    half = REAL(1) / 2
    mixed_chord = REAL(3) / 4 + (half + 2*c(N))**2
    short_cosine = fold_cosine(N, 6, 3)
    # An exterior cap and the lower collar make a strictly convex seam iff
    # their interior fold cosines sum to a positive number.
    seam = {}
    for k in (4, 5):
        seam[k] = [REAL.cmp(fold_cosine(M, a, b), short_cosine)
                   for a, b in ((3, k), (k, 3))]
    checks = {
        '(3,5) triangular panel has apex gap above 60 degrees':
            REAL.gt(c(5)-c(N), half),
        '(3,5) trapezoid has slant gap above 120 degrees':
            REAL.lt(c(N)-c(5), -half),
        'no sector sum strictly between 120 and 132 degrees':
            not split_fans(angle(6), 2-angle(6)-angle(5)) and
            all(not angle(6)<angle(k)<2-angle(6)-angle(5) for k in LABELS),
        '(3,8) triangular spoke has distinct trivalent folds':
            fold_cosine(8, 3, N) != fold_cosine(8, 3, 8),
        '(3,8) trapezoid has slant gap above 90 degrees':
            REAL.lt(c(N)-c(8), 0),
        '(4,5) spoke can continue only with one 16-sector':
            not split_fans(angle(N), 2-angle(4)-angle(5)) and
            sum(angle(k)==angle(N) for k in LABELS)==1,
        '(3,6) double-obtuse spoke gap lies between 108 and 120 degrees':
            between(c(6), c(N)+half, c(5)),
        '(3,6) triangle apex flanked by two 6-sectors has incompatible spoke':
            fold_cosine(3, 6, N) != fold_cosine(3, 6, 6),
        '(3,6) triangle apex with mixed neighbor labels has gap between 90 and 108 degrees':
            between(2, mixed_chord, 2-2*c(5)),
        'continuing cap fans at the two possible section angles':
            split_fans(angle(M), 1)==[(3,4),(3,5)] and split_fans(angle(N), 1)==[(3,5)],
        'different section angles cannot meet along a 5-panel':
            fold_cosine(M, 5, 3) != fold_cosine(N, 5, 3),
        'different section angles cannot meet along a 3-panel':
            between(fold_cosine(M, 3, 5), fold_cosine(N, 3, 5), fold_cosine(M, 3, 4)),
        'uniform octagonal section forces a common companion label on all 3-edges':
            fold_cosine(M, 3, 5) != fold_cosine(M, 3, 4),
        'strictly convex seams for (3,4), reflex on every 3-edge for (3,5)':
            seam == {4:[1,1], 5:[-1,1]},
        'no split cap at a second-layer triangle apex':
            not split_fans(angle(4), 2-2*angle(4)-angle(3)),
        'no split cap at a second-layer trapezoid end':
            not split_fans(angle(M), 2-angle(6)-angle(4)),
    }
    for name, ok in checks.items():
        if not ok:
            raise AssertionError(name)
    return dict(seed=N, ordinary=LABELS, strict_comparisons=list(checks),
                section_seam_signs_in_edge_label_order=seam,
                trivalent_nonfamily_ring=[3,6], closed_caps=['square cupola','cut square cupola'])


if __name__ == '__main__':
    report = trivalent_checks()
    OUT.write_text(json.dumps(report, indent=2)+'\n')
    print(len(report['strict_comparisons']), 'angular and seam checks verified')
