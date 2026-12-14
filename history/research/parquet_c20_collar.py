"""Combinatorial and metric replacement of an equiangular rim by a cut antiprism."""
from functools import cache

from flint import arb
from parquet_f_cap_witnesses import add, scale, sub
from parquet_gj_angle_checks import c, s
from parquet_hp_outer import ball
from parquet_layer_links import cross, dot
from parquet_mixed_chains import REAL
from parquet_rim10_search_topology import map_code
from parquet_sixty_q27_exact_read import read_exact
from parquet_sixty_trivalent_sweep import fingerprint


def edges(ring):
    return zip(ring, ring[1:] + ring[:1])


def cut_antiprism(cap, rim):
    nxt = 1 + max(max(r) for r,_ in cap)
    size = 2*len(rim)
    lo = tuple(range(nxt, nxt+size))
    result = list(cap)
    for i,(a,b) in enumerate(edges(rim)):
        A, B = lo[2*i:2*i+2]
        result.append(((a,b,B,A), (3,3,6,6)))
        result.append(((a,A,lo[2*i-1]),(3,3,3)))
    result.append((lo,(size,)*size))
    return result


def code(faces):
    return fingerprint(map_code(faces, None))


def unit(v):
    return scale(v, 1/dot(v,v).sqrt())


@cache
def collar_frame(rim_size=10):
    # Two incident rim rays span a horizontal, positively oriented plane.
    # P, Q are the two new corners near their common vertex at unit spoke length.
    size=2*rim_size
    q=(1+c(size))/(2*s(size))
    h=(REAL(3)/4-q*q).sqrt()
    co,si=-c(rim_size),s(rim_size)
    P=(REAL(1)/2,-q,h)
    Q=(-co/2-q*si,si/2-q*co,h)
    small=sub(P,Q)
    assert dot(P,P)==1 and dot(Q,Q)==1 and dot(small,small)==1
    # The two end slopes of the connecting edge turn by pi/rim_size.
    assert small==(-c(size),-s(size),REAL(0))
    assert dot(small,(co,-si,REAL(0)))==-c(size)
    return q,h


def verify_geometry(model, cap, rim, augmented):
    """Reconstruct the replacement collar and certify every face support."""
    rim_size=len(rim)
    old = {v for ring,_ in cap for v in ring}
    exact = {v['id']:tuple(read_exact(x) for x in v['xyz'])
             for v in model['vertices'] if v['id'] in old}
    a,b,d = (exact[v] for v in rim[:3])
    normal = cross(sub(b,a), sub(d,b))
    for i,v in enumerate(rim):
        assert dot(normal,sub(exact[v],a))==0
        u=sub(exact[rim[i-1]],exact[v])
        w=sub(exact[rim[(i+1)%rim_size]],exact[v])
        assert dot(u,w)/(dot(u,u)*dot(w,w)).sqrt()==c(rim_size)
        assert REAL.cmp(dot(cross(u,w),normal),0)<0
    coords={v:tuple(map(ball,p)) for v,p in exact.items()}
    a,b,d = (coords[v] for v in rim[:3])
    positive = unit(cross(sub(b,a),sub(d,b)))
    apex = next(coords[k] for k in old if k not in rim)
    side = dot(positive,sub(apex,a))
    assert side>0 or side<0
    down=scale(positive,-1 if side>0 else 1)
    q,h=map(ball,collar_frame(rim_size))
    denominator = 64
    while any(not dot(sub(coords[b],coords[a]),sub(coords[b],coords[a])) > arb(1)/denominator**2
              for a,b in edges(rim)):
        denominator *= 2
    thickness = arb(1)/denominator
    lo = augmented[-1][0]
    for i,(a,b) in enumerate(edges(rim)):
        u = unit(sub(coords[b],coords[a]))
        out = cross(u,positive)
        radial = add(scale(out,q), scale(down,h))
        coords[lo[2*i]] = add(coords[a], scale(add(scale(u,arb(1)/2),radial),thickness))
        coords[lo[2*i+1]] = add(coords[b], scale(add(scale(u,-arb(1)/2),radial),thickness))
    tests = 0
    for ring,_ in augmented:
        a,b,d = (coords[v] for v in ring[:3])
        normal = cross(sub(b,a),sub(d,b))
        sides = [dot(normal,sub(p,a)) for v,p in coords.items() if v not in ring]
        assert all(t>0 for t in sides) or all(t<0 for t in sides)
        tests += len(sides)
    return dict(spoke_length=f'1/{denominator}', certified_new_face_corners=sum(len(r) for r,_ in augmented[len(cap):]), strict_support_checks=tests)


