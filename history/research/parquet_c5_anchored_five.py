"""Strict angular belts with at least one trivalent and one pentavalent C5 corner.

An anchor pair splits the ring into independent open arcs. Traverse quads exactly
until a pentavalent link is encountered from either end. An interval check
of spherical support, with an exact fallback, settles each fixed pentagonal link.
"""
from collections import Counter
from functools import cache
from itertools import product
from flint import ctx
from parquet_c5_anchored import N,FANS,LABELS,OUT,match,odd_counts,save
from parquet_c20_belts import oriented_stars,closed_rings,representatives
from parquet_z_degree_five import route_val,anchor_match,midpoint
from parquet_layer_links import dot,cross,fold_id,fold_cosine,convex
from parquet_mixed_chains import trig,REAL,Undecided
from parquet_hp_outer import ball
from parquet_hp_window import quad_domain,boundary_transfer
from parquet_hp_fives import supporting
from parquet_sixty_54444_belts import merged_states

FIVE=(3,3,3,3)
BELTS=OUT/'parquet-c5-anchored-five.json.gz'

def pent_test(x,sx,y,sy,exact):
    cf,sf=trig(N,exact)
    ca,sa=trig(3,exact)
    u=(1,0,0)
    v=(cf,sf,0)
    w=(ca,sa*x,sa*sx)
    z=(ca*cf+sa*y*sf,ca*sf-sa*y*cf,sa*sy)
    d=dot(w,z)
    def pos(a):
        if exact:return REAL.gt(a,0)
        if a>0:return True
        if a<=0:return False
        raise Undecided
    if not pos(1+2*d) or not pos(1-d): return False
    A=(1-d).sqrt();B=(2+4*d).sqrt()
    k=tuple(A*(a+b)+B*c for a,b,c in zip(w,z,cross(w,z)))
    return all(pos(s) for s in supporting((u,v,z,k,w)))

@cache
def point(x,y):
    a,b=(fold_cosine(j) for j in (x,y));c,d=((1-t*t).sqrt() for t in (a,b))
    try:
        return pent_test(ball(a),ball(c),ball(b),ball(d),False)
    except Undecided:
        return pent_test(a,c,b,d,True)

def walk(e,r,d,edges):
    o=r[e] if d==1 else r[e][::-1]
    path=(N,o)
    while True:
        edge=(e if d==1 else e-1)%N
        if edge in edges and not anchor_match(edges[edge],path):return False
        edges[edge]=path
        e=(e+d)%N
        f=r[e]
        if len(f)!=3:return True
        path=(*path,(N,f if d==1 else f[::-1]))
        if route_val(path) is None:return False

def routes(r):
    edges={}
    for e,s in enumerate(r):
        if len(s)==2 and not all(walk(e,r,d,edges) for d in (-1,1)):return None
    return edges

def prep(r):
    edges=routes(r)
    return None if edges is None else {e:fold_id(route_val(v,True)[0]) for e,v in edges.items()}

@cache
def route_point(a,b):
    try:return pent_test(*route_val(a),*route_val(b),False)
    except Undecided:return pent_test(*route_val(a,True),*route_val(b,True),True)

@cache
def sections(x):
    from parquet_c5_anchored_five_projection import sections as expr_sections,exact
    return tuple((fold_id(exact(a)),fold_id(exact(b))) for a,b in expr_sections(('algebraic',x,0)))

@cache
def chain(x,route,z):
    from parquet_c5_anchored_five_projection import chain as expr_chain
    return expr_chain(('algebraic',x,0),route,('algebraic',z,0))

def main():
    """Generate all anchored five-link angular rings and the fixed subset."""
    from parquet_c5_anchored_five_projection import run
    from parquet_c5_anchored import load
    run()
    data=load(BELTS)
    fixed=data['groups']['strict_fixed']
    save(OUT/'parquet-c5-anchored-five-fixed.json.gz',dict(groups=dict(strict_fixed=fixed)))

if __name__=='__main__':
    with ctx.workprec(192):main()
