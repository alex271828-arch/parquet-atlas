"""The 12--4--12--6 window excludes every degree-five corner of the right heptagon."""
import json
from itertools import combinations_with_replacement

from flint import arb, ctx

from parquet_face_domains import canonical_face, get_catalogue
from parquet_hp_window import quad_domain
from parquet_k_belts import FACE as K, Q, REAL, RETIRED as BEFORE_K
from parquet_mixed_chains import four_states, trig
from parquet_right_octagon_fives import permits_pentagon
from parquet_trivalent_ring import dihedral_ball, stars


def certify():
    face = (4,12,12,4,12,6,12)
    catalogue = get_catalogue(BEFORE_K | {canonical_face(K)})
    # Each 90-degree corner has a 150-degree neighbor that is adjacent
    # to the 120-degree corner.  Degree five forces four 60-degree sectors.
    for i in (0,3):
        assert any(tuple(face[(i+d*k)%len(face)] for k in (-1,0,1,2))
                   == (12,4,12,6) for d in (-1,1))
    arms = [s for s in stars(12) if catalogue.admits_edge(3,s[0])]
    assert arms == [(3,n) for n in range(5,12)]+[(6,3)]
    assert four_states(12) == [Q]
    with ctx.workprec(160):
        fixed = {s: dihedral_ball(12,*s) for s in arms}
        lo, hi = quad_domain(12,Q)
        assert REAL.lt(-REAL(5)/32,lo) and REAL.gt(REAL(5)/32,hi)
        # Cover the entire closed interval, allowing independent folds
        # at the two neighbors of the degree-five right angle.
        cells = [arb(2*j+1,1)/128 for j in range(-10,10)]
        assert not any(permits_pentagon(x,y) for x in cells for y in fixed.values())
        assert not any(permits_pentagon(x,y) for x,y in combinations_with_replacement(cells,2))
        pairs = [(a,b) for a,b in combinations_with_replacement(arms,2)
                 if permits_pentagon(fixed[a],fixed[b])]
    assert all(a[0]==b[0]==3 for a,b in pairs)
    ns = [(a[1], b[1]) for a,b in pairs]
    assert ns == [(7,11),(8,8),(8,9),(8,10),(8,11),(9,9),(9,10)]
    for n in {n for p in ns for n in p}:
        assert catalogue.neighbors(n) == {n}
        # A 120-degree corner with a label >=7 cannot be quadrivalent,
        # since the other two sectors would have total at least 120.
        # For the trivalent link the shared fold forces this cosine
        # of the remaining angle; it lies strictly between cos90, cos60.
        c = REAL(3).sqrt()/2 + trig(n,True)[0]
        assert REAL.gt(c,0) and REAL.lt(c,REAL(1)/2)
    return {'seed':face,'five_corner_state':(3,3,3,3),
            'admissible_eave_pairs_before_120_corner':ns,
            'angular_belts_with_degree_five':0}


if __name__ == '__main__':
    print(json.dumps(certify(),indent=2))
