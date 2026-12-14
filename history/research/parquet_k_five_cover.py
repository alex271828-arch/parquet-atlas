"""Dyadic cover of both free folds of the all-triangle crown, degree-five floor K belt."""
from collections import Counter
from fractions import Fraction
import json

from flint import ctx

from parquet_hp_outer import ball
from parquet_hp_window import boundary_transfer
from parquet_k_belts import Q, REAL
from parquet_k_five_rim import graph
from parquet_k_quad_roof import STRICT_WINDOWS
from parquet_octagon_44_roots import rational, root_ball


def cover(window):
    # The eave transfer is decreasing and involutive. The entire side
    # fold interval is thus enclosed by evaluating only its two endpoints.
    side = [ball(boundary_transfer(12,Q,REAL(rational(v)))) for v in window]
    x = side[0].union(side[1])
    leaves = Counter()
    covered = Fraction(0)
    pending = [(Fraction(0),Fraction(1),0)]
    while pending:
        a,b,depth = pending.pop()
        t = root_ball((a,b))
        floor = 2*t*t-1
        sine = 2*t*(1-t*t).nonnegative_part().sqrt()
        if not graph(4,x,floor,sy=sine,crown_triangles=True,consistent=True):
            leaves[depth] += 1
            covered += b-a
            continue
        if depth>=27:
            raise ArithmeticError(f"Unresolved floor parameter on [{a},{b}] at crown {window}")
        mid = (a+b)/2
        pending.extend(((a,mid,depth+1),(mid,b,depth+1)))
    assert covered==1
    return {'six_twelve_cosine':list(map(str,window)), 'half_angle_floor_parameter':['0','1'],
            'terminal_boxes_by_depth':dict(sorted(leaves.items())), 'survivors':0}


if __name__ == '__main__':
    with ctx.workprec(144):
        print(json.dumps([cover(window) for window in STRICT_WINDOWS],indent=2))
