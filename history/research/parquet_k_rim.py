"""Shared rim links over one-parameter quadrivalent belts of K.

Each graph vertex is a whole edge panel together with the whole corner
faces at its two ends. Closed walks agree on the corner faces and on the
exterior fold along every rim edge whose two endpoint links are bounded.
All rejection tests use outward-rounded Arb enclosures.
"""
from functools import cache
from itertools import product

from flint import arb

from parquet_face_domains import canonical_face, get_catalogue
from parquet_hp_outer import ball, sin_from_cos
from parquet_hp_window import quad_domain
from parquet_layer_belts import layer_word_domains
from parquet_layer_links import interval_outer_link
from parquet_octagon_33_rim import known_chain, sector_menu
from parquet_layer_links import angle, dot
from parquet_pentagon_bounds import FACE as P, RETIRED
from parquet_trivalent_ring import trig_ball

K = (6, 6, 12, 4, 4, 12)
Q = (3, 3, 3)
FLOORS = (Q, (3,3,4), (3,4,3), (3,4,4), (3,5,3), (3,5,4), (6,3,3))
CAT = get_catalogue(RETIRED | {canonical_face(P)})


@cache
def domain(f, state):
    return tuple(map(ball, quad_domain(f, state)))


def quadrilateral(f, state, x):
    """Return the outgoing fold and the two spoke cosines, in order."""
    low, high = domain(f, state)
    if x < low or x > high:
        return None
    cf,sf = trig_ball(f)
    ca,sa = trig_ball(state[0])
    cb,sb = trig_ball(state[1])
    cc,sc = trig_ball(state[2])
    t = ca*cf + sa*x*sf
    ell = (ca-t*cf)/sf
    h = sa*sin_from_cos(x)
    p = (cb-t*cc)/sc
    norm = ell*ell+h*h
    if not norm > 0:
        return arb(0,1), (arb(0,1), arb(0,1))
    disc = norm-p*p
    if disc < 0:
        return None
    y = (ell*p-h*disc.nonnegative_part().sqrt())/norm
    return y, ((cf*cc+sf*sc*y-ca*cb)/(sa*sb),
               (cf*ca+sf*sa*x-cc*cb)/(sc*sb))


def setup(m, q, x):
    crown = (3,m,3)
    eave = quadrilateral(12,Q,x)
    floor = quadrilateral(4,q,x)
    if eave is None or floor is None:
        return
    roof = quadrilateral(6,crown,eave[0])
    if roof is None:
        return
    a,b,c = roof[1],eave[1],floor[1]
    belt = (crown,crown,Q,q,q[::-1],Q)
    return belt, (a,a[::-1],b[::-1],c,c[::-1],b)


# A single missing sector of label >30. Every such face is equiangular.
LARGE = -1


def edge_labels(i,j):
    if LARGE in (i,j):
        return i==j or max(i,j)>30
    return CAT.admits_edge(i,j)


def just_edge(a, b):
    if a is None or b is None:
        return a != () and b != ()
    return any(edge_labels(v[2],w[0]) and v[3].overlaps(w[1]) for v in a for w in b)


def across(interior, a, b):
    if not interior:
        return just_edge(a, b)
    if a == () or b == ():
        return False
    if len(interior)>1 or a is None or b is None:
        return True
    # The faces across the two rim edges must be distinct: each already
    # shares one edge with the convex face containing this rim arc.
    if any(state[2]==LARGE for state in a) or any(state[0]==LARGE for state in b):
        return True
    z, = interior
    return any(interval_outer_link((i,z,j),(left[3],right[1])) is not False
               for left in a for right in b
               for i in CAT.neighbors(left[2]) for j in CAT.neighbors(right[0]))


def graph(m, q, x, full=False):
    data = setup(m,q,x)
    if data is None:
        return ()
    belt, spokes = data
    panels, corners = layer_word_domains(belt,CAT)

    @cache
    def menu(labels, keys):
        folds=[spokes[i][k] for i,k in keys]
        if 1<=sum(map(angle,labels))<2:
            rays=known_chain(labels,folds)
            if dot(rays[0],rays[-1])<trig_ball(30)[0]:
                # The remaining budget is at most 180 degrees; the largest
                # sum of two allowed angles strictly below it is 168 degrees.
                return ((LARGE,arb(0,1),LARGE,arb(0,1),True),)
        return sector_menu(labels,folds)

    @cache
    def panel_ends(i, p, l, r):
        j = (i+1)%6
        if len(p)==3:
            tip = menu((l,p[2],r),((i,1),(j,0)))
            return (tip,tip) if tip != () else None
        a = menu((l,p[-1]),((i,1),))
        b = menu((p[2],r),((j,0),))
        if a == () or b == () or not across(p[-2:2:-1],a,b):
            return None
        return a,b

    tables=[]
    for i in range(6):
        j=(i+1)%6
        table={}
        for a,p,b in product(corners[i],panels[i],corners[j]):
            tips=panel_ends(i,p,a[-1],b[1])
            if tips is not None:
                table[a,p,b]=tips
        if not table:
            return ()
        tables.append(table)

    def through(c, left, right):
        return across(c[2:-1],left,right)

    # Arc consistency removes paths that cannot be extended in either direction.
    while True:
        changed=False
        for i in range(6):
            next_t=tables[(i+1)%6]
            table=tables[i]
            survivors=set()
            forward=set()
            for p,(_,r) in table.items():
                for t,(l,_) in next_t.items():
                    if p[2]==t[0] and through(p[2],r,l):
                        survivors.add(p)
                        forward.add(t)
            if not survivors:
                return ()
            if len(table)>len(survivors) or len(next_t)>len(forward):
                changed=True
                tables[i]={p:table[p] for p in survivors}
                tables[(i+1)%6]={t:next_t[t] for t in forward}
        if not changed:
            break
    if full:
        return tables
    return tuple(len(t) for t in tables)


def quadrivalent_cover(m,q):
    from collections import Counter
    from fractions import Fraction
    # The 150-degree corner with three 60-degree sectors has this strict
    # domain. A larger closed rational interval covers both limiting folds.
    low,high=domain(12,Q)
    assert low>-arb(5)/32 and high<arb(5)/32
    pending=[(-5,5,5)]
    leaves=Counter()
    total=Fraction(0)
    while pending:
        a,b,n=pending.pop()
        x=(arb(a)/2**n).union(arb(b)/2**n)
        if graph(m,q,x):
            assert n<32,(m,q,a,b,n)
            pending.extend(((2*a,a+b,n+1),(a+b,2*b,n+1)))
        else:
            leaves[n-5]+=1
            total+=Fraction(b-a,2**n)
    assert total==Fraction(10,32)
    return {'crown_middle':m,'floor':q,'starting_interval':['-5/32','5/32'],
            'terminal_boxes_by_depth':dict(sorted(leaves.items()))}


if __name__=='__main__':
    import json
    from flint import ctx
    with ctx.workprec(160):
        print(json.dumps([quadrivalent_cover(3,q) for q in FLOORS],indent=2))
