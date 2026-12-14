"""Exact inequalities for the quadrivalent 16-gon belt and its virtual triangle strip."""
import json
from itertools import combinations_with_replacement
from pathlib import Path

from parquet_gj_angle_checks import angle, c, fold_cosine, s
from parquet_mixed_chains import REAL, quad_step


LABELS = (3, 4, 5, 6, 8, 10, 12, 16)
OUT = Path(__file__).resolve().parents[1] / 'output' / 'parquet-c16-quadrivalent.json'


def check():
    half = REAL(1)/2
    three_quarters = REAL(3)/4
    cosine = -c(16)             # cos(2t), t = pi/16
    sine = s(16)
    tan_squared = (1-cosine)/(1+cosine)
    height_range = three_quarters.sqrt() - (three_quarters-tan_squared/4).sqrt()
    high = -c(60)               # sin(84 degrees)
    low = s(5)                  # sin(72 degrees)
    def upper_squared_chord(h,l):
        return (h*h+l*l-2*cosine*h*l)/(sine*sine)+height_range**2

    u0 = upper_squared_chord(high,cosine)
    u1 = upper_squared_chord(high,low)
    fans = sorted(fan for n in (1,2) for fan in combinations_with_replacement(LABELS,n)
                  if sum(map(angle,fan))<1)
    split = [f for f in fans if len(f)==2 and sum(map(angle,f))>angle(10)]
    limit = fold_cosine(16,6,3)
    fixed = -s(32)/((1-c(32))*REAL(3).sqrt())
    def step(x):
        return quad_step(16,(3,3,3),(x,(1-x*x).sqrt()),True)
    checks = {
        'no true link at the two fold endpoints': step(-limit) is None and step(limit) is None,
        'the symmetric antiprism fold': step(fixed)[0] == fixed,
        'asymmetric link involution control': step(REAL(0))[0] != 0 and step(step(REAL(0))[0])[0] == 0,
        'no complementary sector sum above 168 degrees below 180 degrees':
            max(sum(map(angle,f)) for f in fans)==angle(30),
        'double-obtuse hinge has gap strictly between 108 and 120 degrees':
            REAL.lt(half-cosine,c(5)),
        'U(sin84,cos22.5) < 990/1000': REAL.lt(u0,REAL(990)/1000),
        'U(sin84,sin72) < 997/1000': REAL.lt(u1,REAL(997)/1000),
        'beta above 144 implies mixed apex chord greater than 2 sin54':
            REAL.gt(three_quarters+(2*low-half)**2,2-2*c(5)),
        'ascending fold less than -1/3': REAL.lt((1-4*low)/3,-REAL(1)/3),
        'split fans at gap above 144 degrees': split==[(3,4),(3,5)],
        'pentagon triangle and trapezoid gap cutoffs': c(5)-c(10)==half,
        'no sector or combination strictly between 120 and 132 degrees':
            all(not angle(6)<sum(map(angle,f))<2-angle(6)-angle(5) for f in fans),
    }
    for name, passed in checks.items():
        if not passed:
            raise ArithmeticError(name)
    return dict(seed=16, exterior=[3,3,3], strict_fold_cosine_endpoints=
                ['-tan(pi/16)/sqrt(3)','tan(pi/16)/sqrt(3)'],
                closure_cosine='-tan(pi/32)/sqrt(3)',
                outcome='16-antiprism', nonfamily_types=0, exact_checks=list(checks))


if __name__=='__main__':
    record = check()
    OUT.write_text(json.dumps(record, indent=2)+'\n')
    print(record['outcome'], len(record['exact_checks']), 'exact checks')
