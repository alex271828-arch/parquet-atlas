"""First-rim obstruction at any degree-five acute corner of (3,12,12)^2."""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement
import json

from flint import arb, ctx

from parquet_face_domains import canonical_face, get_catalogue
from parquet_hp_outer import sin_from_cos
from parquet_hp_window import quad_domain
from parquet_k_rim import Q, quadrilateral
from parquet_layer_links import cross, dot, interval_outer_link
from parquet_mixed_chains import REAL, tri_cos
from parquet_octagon_44_roots import root_ball
from parquet_pentagon_bounds import corner_states
from parquet_right_heptagon_belts import FACE as G, RETIRED as BEFORE_G
from parquet_trivalent_ring import stars, transitions, trig_ball


FACE = (3, 12, 12)*2
RETIRED = BEFORE_G | {canonical_face(G)}
CATALOGUE = get_catalogue(RETIRED)
WINDOW = Fraction(-5, 32), Fraction(5, 32)


def pentagon_spokes(state, x, y):
    """Enclose the three internal spoke cosines or prove there is no convex link."""
    labels = tuple(trig_ball(n) for n in state)
    (ca,sa),(cb,_),(cc,_),(ce,se) = labels
    half,sine = trig_ball(3)
    u, v = (1, 0, 0), (half, sine, 0)
    w = (ca, sa*x, sa*sin_from_cos(x))
    z = (ce*half + se*y*sine, ce*sine - se*y*half, se*sin_from_cos(y))
    d = dot(w,z)
    denom = 1-d*d
    if not denom > 0:
        return (arb(0,1),)*3
    p, q = (cb-cc*d)/denom, (cc-cb*d)/denom
    hsq = (1-p*cb-q*cc)/denom
    if hsq < 0:
        return None
    h = hsq.nonnegative_part().sqrt()
    m = tuple(p*i+q*j+h*k for i,j,k in zip(w,z,cross(w,z)))
    rays = (u,w,m,z,v)
    for i in range(5):
        normal = cross(rays[i],rays[(i+1)%5])
        if any(dot(normal,rays[(i+j)%5]) > 0 for j in (2,3,4)):
            return None
    return tuple((dot(rays[i-1],rays[i+1])-a*b)/(s*t)
                 for i,((a,s),(b,t)) in enumerate(zip(labels,labels[1:]),1))


@cache
def edge_arcs(a,b,catalogue):
    # Read the exposed part of a panel backwards between its spokes.
    return tuple(sorted({w[:1:-1] for w in catalogue.edge_words(a,b)}))


@cache
def corner_arcs(a,catalogue):
    return tuple(sorted({w[1:] for w in catalogue.corner_words(a)}))


def eave_spokes(arm,x):
    if arm != Q:
        return (tri_cos(*arm,12,False),)
    pair = quadrilateral(12,Q,x)
    return None if pair is None else pair[1]


def possible_open_rim(start, slots):
    """Check each forced chain of sectors on an open part of the first rim.

    slots give (arcs, cosine of the spoke into the arc). A single-label arc
    continues at the same tip. A longer arc ends the current tip and opens the
    next one at its final label. Only the incoming label of the final panel is
    used, since the patch stops there.
    """
    @cache
    def follow(i,labels,indices):
        arcs, _ = slots[i]
        for arc in arcs:
            chain = labels+(arc[0],)
            keys = indices+(i,)
            final = i+1 == len(slots)
            if len(arc)==1 and not final:
                if follow(i+1,chain,keys):
                    return True
            elif interval_outer_link(chain,tuple(slots[j][1] for j in keys)) is not False:
                if final or follow(i+1,(arc[-1],),()):
                    return True
        return False
    return any(follow(0,(a,),()) for a in start)


def possible(state,left,right,x,y,catalogue):
    mid = pentagon_spokes(state,x,y)
    if mid is None:
        return False
    l, r = eave_spokes(left,x), eave_spokes(right,y)
    if l is None or r is None:
        return False
    # Each pair of eaves exposes opposite readings of the same state.
    # Start on the shared panel of the left pair, walk over the chosen
    # acute corner and stop on the shared panel of the right pair.
    start = {arc[-1] for arc in edge_arcs(left[-1],left[-1],catalogue)}
    slots = []
    if left==Q:
        slots.append((corner_arcs(3,catalogue),l[-1]))
    slots.extend(((edge_arcs(left[0],state[0],catalogue),l[0]),
                  (corner_arcs(state[1],catalogue),mid[0]),
                  (corner_arcs(state[2],catalogue),mid[1]),
                  (edge_arcs(state[3],right[0],catalogue),mid[2])))
    if right==Q:
        slots.append((corner_arcs(3,catalogue),r[0]))
    slots.append((edge_arcs(right[-1],right[-1],catalogue),r[-1]))
    return possible_open_rim(start,slots)


def exclude(state,left,right,catalogue):
    """Cover the independent eave folds. Bisections are nested and closed."""
    pending = [(WINDOW,WINDOW,0)]
    depths = Counter()
    while pending:
        a,b,depth = pending.pop()
        x = root_ball(a) if left==Q else tri_cos(12,*left,False)
        y = root_ball(b) if right==Q else tri_cos(12,*right,False)
        if not possible(state,left,right,x,y,catalogue):
            depths[depth] += 1
            continue
        if depth>=24 or left!=Q and right!=Q:
            raise ArithmeticError((state,left,right,a,b))
        split_left = left==Q and (right!=Q or a[1]-a[0]>=b[1]-b[0])
        lo,hi = a if split_left else b
        mid = (lo+hi)/2
        for part in ((lo,mid),(mid,hi)):
            pending.append((part if split_left else a,b if split_left else part,depth+1))
    assert sum(Fraction(n,2**depth) for depth,n in depths.items()) == 1
    return depths


def certify_window(face,catalogue):
    """Test every possible degree-five seed corner via its two 12,12 arms."""
    acute = [i for i,a in enumerate(face) if a==3]
    assert acute and all(a==3 or a>=6 for a in face)
    assert len(face)>=5 and all(
        tuple(face[(i+j)%len(face)] for j in range(-2,3))==(12,12,3,12,12)
        for i in acute)
    with ctx.workprec(160):
        # An icosahedral vertex is an independent sign/ordering control.
        ico = -arb(5).sqrt()/3
        assert all(x.overlaps(ico) for x in pentagon_spokes((3,)*4,ico,ico))
        assert possible_open_rim({3},[(((3,),),ico),(((3,3),),ico),(((3,),),ico)])
        # Reversing an asymmetric link exchanges the two outside spokes.
        state = (3,4,3,3)
        x,y = (tri_cos(12,3,n,False) for n in (8,10))
        first = pentagon_spokes(state,x,y)
        reverse = pentagon_spokes(state[::-1],y,x)
        assert first is not None and reverse is not None
        assert not first[0].overlaps(first[2])
        assert all(a.overlaps(b) for a,b in zip(first,reverse[::-1]))
        states = [s for s in corner_states(3) if len(s)==4]
        assert len(states)==9 and all(s.count(3)>=3 and max(s)<=5 for s in states)
        tri = tuple(stars(12))
        assert len(tri)==17
        adjacent = transitions(12,12,True,catalogue)
        assert set(adjacent)==set(tri) and all(v==[s[::-1]] for s,v in adjacent.items())
        lo,hi = quad_domain(12,Q)
        assert REAL.lt(-REAL(5)/32,lo) and REAL.lt(hi,REAL(5)/32)
        assert all(not (REAL.lt(lo,x) and REAL.lt(x,hi))
                   for s in tri if catalogue.admits_edge(3,s[0])
                   for x in (tri_cos(12,*s,True),))
        cases,leaves,maxima = Counter(),Counter(),Counter()
        for left,right in combinations_with_replacement(tri+(Q,),2):
            free = int(left==Q)+int(right==Q)
            for s in states:
                if not (catalogue.admits_edge(left[0],s[0]) and
                        catalogue.admits_edge(s[-1],right[0])):
                    continue
                depths = exclude(s,left,right,catalogue)
                cases[free] += 1
                leaves[free] += sum(depths.values())
                maxima[free] = max(maxima[free],max(depths))
        return {'seed':face,'precision_bits':160,'acute_degree_five_states':states,
                'free_eave_cosine_cover':['-5/32','5/32'],
                'local_cases_by_number_of_free_arms':dict(sorted(cases.items())),
                'terminal_boxes_by_number_of_free_arms':dict(sorted(leaves.items())),
                'maximum_depth_by_number_of_free_arms':dict(sorted(maxima.items())),
                'degree_five_first_rim_survivors':0}


def certify():
    result = certify_window(FACE,CATALOGUE)
    assert result['local_cases_by_number_of_free_arms']=={0:212,1:44,2:5}
    return result


if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
