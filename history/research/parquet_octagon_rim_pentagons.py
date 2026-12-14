"""Pentagon apex and rim obstructions for the anchored octagon belts 3 and 42."""

from itertools import product

from flint import arb, ctx

from parquet_eleven_55_links import certify as pentagon_apex
from parquet_hp_outer import ball, neighbors, sin_from_cos
from parquet_layer_belts import layer_cycle
from parquet_layer_links import angle, cross, dot, gap_label, interval_outer_link
from parquet_mixed_chains import tri_cos, trig
from parquet_octagon_anchored import FACE
from parquet_trivalent_ring import trig_ball


TRIANGLE = (3, 3, 3)
TRAPEZOID = (3, 3, 6, 6)
PENTAGON = (5,)*5


def _pentagon_windows(spoke, roof):
    """Enclose a common fold on the roof edge from a (3,5) spoke to the apex.

    The other roof edge's fold is already fixed at a (5,4,12) spoke end.
    Return rational dyadic enclosures; an undecided test retains the whole box.
    """
    c3, s3 = trig(3, True)
    c5, s5 = trig(5, True)
    gap = c3*c5 + s3*s5*spoke
    budget = 2-angle(3)-angle(5)
    assert gap_label(gap, budget) is None
    # At least two new sectors. A label >=8 with even the smallest second
    # sector would exhaust the budget. This includes all five-valent options.
    assert angle(8)+angle(3) >= budget
    limited = {}
    depth = 20
    for h in range(3, 8):
        for a, b in product(neighbors(h), neighbors(12)):
            cells = [0]
            for k in range(1, depth+1):
                scale = 2**(k-1)
                following = []
                for old in cells:
                    for j in (2*old, 2*old+1):
                        lo = arb(j-scale)/scale
                        hi = arb(j+1-scale)/scale
                        x = lo.union(hi)
                        if (interval_outer_link((3,5,h), (ball(spoke),x)) is not False and
                                interval_outer_link((a,5,b), (x,ball(roof))) is not False):
                            following.append(j)
                cells = following
                if not cells:
                    break
            if cells:
                limited[h,a,b] = cells
    assert set(limited) == {(3,3,3)}
    scale = 2**(depth-1)
    cells = limited[3,3,3]
    interval = (arb(min(cells)-scale)/scale).union(arb(max(cells)+1-scale)/scale)
    return interval


def _other_corner_fold(spoke, x):
    """Enclose the rim fold at the opposite end of the 60-degree corner sector."""
    # Build the three-sector path of lengths (60,108,60) with interior
    # dihedral cosines spoke and x. Its end rays bound the missing sectors.
    c, s = trig_ball(3)
    rays = [(arb(1),arb(0),arb(0)), (c,s,arb(0))]
    for label, fold in ((5,ball(spoke)), (3,x)):
        p, u = rays[-2:]
        tangent = tuple((p_j-c*u_j)/s for p_j,u_j in zip(p,u))
        normal = tuple(v/s for v in cross(p,u))
        c, s = trig_ball(label)
        height = sin_from_cos(fold)
        rays.append(tuple(c*u_j+s*(fold*v+height*n) for u_j,v,n in zip(u,tangent,normal)))
    u, v = rays[0], rays[-1]
    g = dot(u,v)
    # A single sector cannot bridge the gap strictly between 108 and 120.
    assert trig_ball(6)[0] < g < trig_ball(5)[0]
    budget = 2-sum(map(angle,(3,5,3)))
    assert 2*angle(3) < budget < angle(3)+angle(4)
    # Two 60-degree sectors meet at w. The positive choice of the normal
    # puts w opposite the known path across its closing diagonal.
    midpoint = tuple((a+b)/(2*(1+g)) for a,b in zip(u,v))
    height = ((1-dot(midpoint,midpoint))/(1-g*g)).sqrt()
    w = tuple(a+height*b for a,b in zip(midpoint,cross(u,v)))
    return (dot(rays[1],w)-c*c)/(s*s)


def pentagonal_roof(spoke, middle):
    # At a (5,4) spoke end, the gap is 150. There is no pair of missing
    # sectors with total strictly between that gap and the available angle.
    budget = 2-angle(5)-angle(4)
    assert not any(angle(12)<angle(a)+angle(b)<budget for a,b in product((3,4,5),repeat=2))
    assert angle(3)+angle(6) >= budget
    roof = tri_cos(5,12,4,True)
    x = _pentagon_windows(spoke,roof)
    y = _other_corner_fold(spoke,x)
    # A corner-only triangle has one rim edge. Transport y to its far end.
    # Across a triangular edge face both spokes share one tip; across a
    # trapezoid the endpoint lies on a 120-degree corner.
    for a in neighbors(3):
        for far in (3,6):
            assert interval_outer_link((a,3,3,far),(y,ball(middle),ball(middle))) is False
        assert interval_outer_link((a,3,6),(y,ball(middle))) is False

    # In the all-trapezoid block the two central 120-degree sectors
    # leave less room than two new sectors (positive defect), so the
    # known central spoke forces a single upper pentagon angle.
    assert middle == tri_cos(6,6,5,True) and 2-2*angle(6) == 2*angle(3)
    z = ball(tri_cos(6,5,6,True))
    for a,b in product(neighbors(3),neighbors(5)):
        assert interval_outer_link((a,6,b),(y,z)) is False

    return x,y


def _check_42(row):
    belt = tuple(map(tuple,row['corner_states']))
    assert belt == ((5,3,3),(3,3,5),(5,4),(4,5))*2
    spokes = layer_cycle(FACE, belt)[2]
    spoke, middle = spokes[0]
    assert all(spokes[i] == ((spoke,middle) if i%4 == 0 else (middle,spoke))
               for i in (0,1,4,5))
    assert all(spokes[i][0] == tri_cos(5,4,12,True) for i in (2,3,6,7))
    x,y = pentagonal_roof(spoke,middle)
    counts = {'corner_triangle':0, 'all_trapezoids':0}
    for assignment in row['survivors']:
        edges = tuple(map(tuple,assignment['edge_words']))
        corners = tuple(map(tuple,assignment['corner_words']))
        assert all(edges[i] == PENTAGON for i in (1,3,5,7))
        assert all(edges[i] == (4,)*4 for i in (2,6))
        assert all(edges[i] in (TRIANGLE,TRAPEZOID) for i in (0,4))
        assert all(corners[i] == () for i in (2,3,6,7))
        for i in (0,4):
            assert corners[i] in (TRIANGLE,TRAPEZOID)
            assert corners[i+1] in (TRIANGLE,(3,6,6,3))
        if TRIANGLE in corners:
            counts['corner_triangle'] += 1
        else:
            assert edges[0] == edges[4] == TRAPEZOID
            counts['all_trapezoids'] += 1
    assert sum(counts.values()) == len(row['survivors'])
    return {'input_orbits':len(row['survivors']), 'excluded_by':counts,
            'common_pentagon_roof_fold_cosine_enclosure':str(x),
            'carried_corner_rim_fold_cosine_enclosure':str(y),
            'surviving_assignment_indices':[]}


def check_belt(index, row):
    """Certify every supplied marked assignment, preserving the census order."""
    with ctx.workprec(192):
        if index == 42:
            return _check_42(row)
        if index != 3:
            raise ValueError('Expected belt 3 or belt 42')
        assert tuple(FACE[4:6]) == (6,6)
        assert tuple(map(tuple,row['corner_states'][4:6])) == ((5,5),(5,5))
        for a in row['survivors']:
            assert all(tuple(a['edge_words'][i]) == PENTAGON for i in (3,4,5))
            assert not any(a['corner_words'][4:6])
        assert pentagon_apex(((6,6),))['strictly_convex_completions_of_pentagon_apex'] == 0
        return {'input_orbits':len(row['survivors']), 'obstructed_pentagon_edge':4,
                'surviving_assignment_indices':[]}


if __name__ == '__main__':
    import json
    from pathlib import Path
    source = Path(__file__).resolve().parents[1] / 'output' / 'parquet-octagon-anchored-layers.json'
    rows = {r['belt_index']:r for r in json.loads(source.read_text())['belts']}
    print(json.dumps({i:check_belt(i,rows[i]) for i in (3,42)}, indent=2))
