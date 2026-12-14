"""Exact tests on the constant-corner trivalent C12 rings, except the (3,6) collar."""
import json
from itertools import combinations_with_replacement
from pathlib import Path

from parquet_gj_angle_checks import angle, c, fold_cosine
from parquet_mixed_chains import REAL


N = 12
LABELS = (3, 4, 5, 6, 8, 10, 12)
OUT = Path(__file__).resolve().parents[1] / 'output' / 'parquet-c12-trivalent.json'


def split_fans(lower, upper):
    return [f for d in range(2, 6) for f in combinations_with_replacement(LABELS, d)
            if lower < sum(map(angle, f)) < upper]


def trivalent_checks():
    half = REAL(1)/2
    checks = {
        'The (3,5) triangular apex needs a gap larger than 60 degrees':
            REAL.gt(c(5)-c(N), half),
        'The (3,5) trapezoid end needs a gap larger than 120 degrees':
            REAL.lt(c(N)-c(5), -half),
        'No sectors can span a gap above 120 degrees in the pentagon slant budget':
            not split_fans(angle(6), 2-angle(5)-angle(6))
            and all(not angle(6)<angle(k)<2-angle(5)-angle(6) for k in LABELS),
        'At a (4,5) spoke the possible (3,4) split of 150 degrees is exactly flat':
            angle(3)+angle(4)==angle(N)
            and not split_fans(angle(N), 2-angle(4)-angle(5)),
        'A (4,5) spoke has the unique single 150-degree sector':
            [k for k in LABELS if angle(k)==angle(N)]==[N],
        'A further disk on the rectangle belt forces (3,5)':
            split_fans(angle(N),1)==[(3,5)],
    }
    for k in (8,10):
        checks[f'(3,{k}) triangle apex is trivalent and its spoke folds disagree'] = (
            0<2-angle(3)-2*angle(k)<angle(3)
            and fold_cosine(3,k,N)!=fold_cosine(3,k,k))
        checks[f'(3,{k}) trapezoid end needs a strictly obtuse gap but fits only a 3 or 4'] = (
            REAL.lt(c(N)-c(k),0)
            and [a for a in LABELS if angle(a)<2-angle(6)-angle(k)]==[3,4]
            and 2*angle(3)>=2-angle(6)-angle(k))
    for name, passed in checks.items():
        if not passed:
            raise ArithmeticError(name)
    return dict(seed=N, ordinary=LABELS, exact_checks=list(checks),
                exclusions=[[3,5],[3,8],[3,10],[4,5]], prism_only=[4,4])


if __name__=='__main__':
    record=trivalent_checks()
    OUT.write_text(json.dumps(record, indent=2)+'\n')
    print(len(record['exact_checks']), 'exact comparisons')
