"""Exact comparisons for the continuous quadrivalent belt of a marked C12."""
from itertools import combinations_with_replacement
from pathlib import Path
import json

from parquet_gj_angle_checks import angle, between, c, fold_cosine, s
from parquet_mixed_chains import REAL, quad_step


LABELS = (3, 4, 5, 6, 8, 10, 12)
OUT = Path(__file__).resolve().parents[1] / 'output' / 'parquet-c12-quadrivalent.json'


def check():
    half = REAL(1)/2
    three_quarters = REAL(3)/4
    C, S = -c(12), s(12)
    tan_squared = (1-C)/(1+C)
    e = three_quarters.sqrt() - (three_quarters-tan_squared/4).sqrt()
    h_max = -c(60)                        # sin(84 degrees)
    l_bound = REAL(91)/100

    def U(h,l):
        return (h*h+l*l-2*C*h*l)/(S*S)+e*e

    lower_sum_squares = (S*S*(1-e*e)-C*(h_max-l_bound)**2)/(1-C)
    pairs = [fan for count in (1,2) for fan in combinations_with_replacement(LABELS,count)]
    below_pi = {sum(map(angle,f)) for f in pairs if sum(map(angle,f))<1}
    split = [f for f in pairs if len(f)==2 and angle(6) < sum(map(angle,f)) < 1]
    strict_limit = fold_cosine(12,6,3)
    fixed = -s(24)/((1-c(24))*REAL(3).sqrt())
    def step(x):
        return quad_step(12,(3,3,3),(x,(1-x*x).sqrt()),True)

    checks = {
        'closed endpoints excluded from the strict link': step(-strict_limit) is None and step(strict_limit) is None,
        'symmetric fold closes the link': step(fixed)[0]==fixed,
        'asymmetric link reverses in two steps': step(REAL(0))[0]!=0 and step(step(REAL(0))[0])[0]==0,
        'largest allowed sum below pi is 168 degrees': max(below_pi)==angle(30),
        'every 6,6 hinge gap exceeds 108 degrees': REAL.lt(half-C,c(5)),
        'mixed apex squared chord exceeds 2 throughout the interval': REAL.gt(three_quarters+(2*C-half)**2,2),
        'mixed apex squared chord exceeds the 108-degree chord at the high parity':
            REAL.gt(three_quarters+(2*(-c(24))-half)**2,2-2*c(5)),
        'two 6-neighbors of a triangular apex give incompatible trivalence':
            REAL.lt((1-4*C)/3,-REAL(1)/3),
        'lower-sine endpoint lies below .91': REAL.lt(C,l_bound),
        'upper unit-distance bound at endpoints of [C,.91] is below one':
            REAL.lt(U(h_max,C),REAL(990)/1000) and REAL.lt(U(h_max,l_bound),REAL(999)/1000),
        'paired gap squared sines exceed 1.8196': REAL.gt(lower_sum_squares,REAL(18196)/10000),
        'upper T has pentagon ray chord above 1.02': REAL.gt(2*c(5)-2+2*lower_sum_squares,REAL(102)/100),
        'twelve-tooth circumferential threshold is strict':
            c(5)-c(10)==half and REAL.lt(c(12),c(10)),
        'all fans splitting a gap above 120 degrees with budget below 180 degrees':
            split==[(3,4),(3,5)],
        'no fill of an upper Z gap strictly between 120 and 132 degrees':
            all(not angle(6)<v<2-angle(6)-angle(5) for v in below_pi),
    }
    for name, result in checks.items():
        if not result:
            raise AssertionError(name)
    return dict(seed=12, exterior=[3,3,3], strict_fold_cosine_endpoints=
                ['-tan(pi/12)/sqrt(3)','tan(pi/12)/sqrt(3)'],
                closure_cosine='-tan(pi/24)/sqrt(3)',
                outcome='12-antiprism',nonfamily_types=0,exact_checks=list(checks),
                exceptional_case='parquet-c12-mixed-quad.json')


if __name__=='__main__':
    record=check()
    OUT.write_text(json.dumps(record,indent=2)+'\n')
    print(record['outcome'],len(record['exact_checks']),'exact checks')
