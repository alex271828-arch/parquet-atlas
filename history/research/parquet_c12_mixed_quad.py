"""Exclude the isolated mixed (3,6) triangular apex of the C12 quadrivalent ring."""
import json
from pathlib import Path

from parquet_f_cap_witnesses import add, dot, scale, sub
from parquet_gj_angle_checks import c, s
from parquet_mixed_chains import REAL, quad_step


OUT = Path(__file__).resolve().parents[1] / 'output' / 'parquet-c12-mixed-quad.json'


def check():
    half = REAL(1)/2
    three = REAL(3)
    s3 = three.sqrt()/2
    ca, sa = -c(12), s(12)  # cos(2t), sin(2t), with t=pi/12
    apothem = (1+ca)/(2*sa)
    low_sine = (half+(2-2*c(5)-three/4).sqrt())/2
    high_radius = low_sine/sa
    high_cos = (apothem-high_radius)/s3
    high_fold = high_cos,(1-high_cos**2).sqrt()
    low_fold = quad_step(12,(3,3,3),high_fold,True)
    assert low_fold is not None and quad_step(12,(3,3,3),low_fold,True)==high_fold
    low_radius = apothem-s3*low_fold[0]
    high_sine = sa*low_radius

    # V0 is the low triangle with a pentagon at its apex. V(-1) is its
    # neighbor across a triangular middle facet; V1 is on the Z side.
    l = (low_radius,REAL(0),s3*low_fold[1])
    h = (high_radius*ca,-high_radius*sa,s3*high_fold[1])
    other = (low_radius*(ca*ca-sa*sa),-2*low_radius*ca*sa,l[2])
    h1 = (h[0],-h[1],h[2])
    o = (apothem,half,REAL(0))
    e = sub(l,h)
    z = sub(h1,o)
    f = sub(other,h)
    p = add(z,scale(e,2*c(5)))
    residual = dot(p,f)
    checks = {
        'the minimum mixed apex chord already exceeds that of 90 degrees':
            REAL.gt(three/4+(2*s3-half)**2,2),
        'mixed gap equals exactly 108 degrees':
            three/4+(2*low_sine-half)**2==2-2*c(5),
        'opposite parity beta_H exceeds 156 degrees':
            REAL.gt(high_sine,-c(30)),
        'high-sector mixed apex gap exceeds 108 degrees':
            REAL.gt(three/4+(2*high_sine-half)**2,2-2*c(5)),
        'the unit rays of both apex fans and outgoing pentagon direction':
            all(dot(v,v)==1 for v in (e,z,f,p)),
        'pentagon uses the convex 108-degree corner at both ends of LH':
            dot(e,z)==-c(5) and dot(e,p)==c(5),
        'remaining high-apex sector is strictly larger than 60 degrees':
            REAL.gt(residual,REAL(40)/100) and REAL.lt(residual,REAL(41)/100),
    }
    for name,passed in checks.items():
        if not passed:
            raise ArithmeticError(name)
    return dict(seed=12, apex='mixed middle angles (3,6)', free_sector=5,
                high_corner_gap_cosine_bounds=['40/100','41/100'],
                required_gap_cosine='1/2',exact_checks=list(checks),closed_types=0)


if __name__=='__main__':
    record=check()
    OUT.write_text(json.dumps(record,indent=2)+'\n')
    print(len(record['exact_checks']), 'exact comparisons')
