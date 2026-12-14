"""Exhaust the C10 rectangle belt and certify a clipped pentagonal pyramid cap for (3,6)."""
from itertools import combinations_with_replacement

from flint import arb, ctx

from parquet_c20_collar import collar_frame, cut_antiprism, code, edges, unit
from parquet_f_cap_witnesses import add, cross, dot, scale, sub, verify_geometry
from parquet_gj_angle_checks import angle, c, fold_cosine, s
from parquet_hp_outer import ball
from parquet_mixed_chains import REAL
from parquet_rim10_family_geometry import angles_for, enclose
from parquet_sixty_q27_exact_read import read_exact
from parquet_z_3344_paired_anchors import save
from parquet_z_trivalent_totals import OUT, read


LABELS = (3,4,5,6,8,10)


def prism_skirt(model):
    faces = [(tuple(r),tuple(w)) for r,w in model['faces']]
    rim, word = faces[0]
    assert word == (10,)*10 and all(set(w).issubset(LABELS) for r,w in faces)
    points = {v['id']:tuple(ball(read_exact(x)) for x in v['xyz']) for v in model['vertices']}
    a,b,c = [points[v] for v in rim[:3]]
    normal = unit(cross(sub(b,a),sub(c,b)))
    side = dot(normal,sub(points[next(v for v in points if v not in rim)],a))
    assert side>0 or side<0
    down = scale(normal,-1 if side>0 else 1)
    first = max(points)+1
    bottom = tuple(range(first,first+10))
    cap = faces[1:] + [(bottom,word)]
    for (a,b),(k,l) in zip(edges(rim),edges(bottom)):
        cap.append(((a,b,l,k),(4,)*4))
        points[k] = add(points[a],scale(down,arb(1)/64))
    comparisons = 0
    for ring,_ in cap:
        a,b,c = [points[v] for v in ring[:3]]
        normal = cross(sub(b,a),sub(c,b))
        values = [dot(normal,sub(p,a)) for v,p in points.items() if v not in ring]
        assert all(d>0 for d in values) or all(d<0 for d in values)
        comparisons += len(values)
    return dict(type=code(cap), faces=cap, height='1/64', strict_support_comparisons=comparisons)


def pyramid_cap():
    # A unit-circumradius pentagonal pyramid has equilateral sides at this height.
    zero,one = REAL(0),REAL(1)
    x,y = one,zero
    points = []
    for i in range(5):
        points.append((x,y,zero))
        x,y = -c(5)*x-s(5)*y,s(5)*x-c(5)*y
    assert x==one and y==zero
    side = sub(points[1],points[0])
    points.append((zero,zero,(dot(side,side)-one).sqrt()))
    rim = tuple(range(5))
    pyramid = [((a,b,5),(3,3,3)) for a,b in edges(rim)]
    cap = cut_antiprism(pyramid,rim)
    q,h = collar_frame(5)
    up = (zero,zero,one)
    for a,b in edges(rim):
        u = unit(sub(points[b],points[a]))
        down = sub(scale(cross(u,up),q),scale(up,h))
        points.append(add(points[a],scale(add(scale(u,one/2),down),one/4)))
        points.append(add(points[b],scale(sub(down,scale(u,one/2)),one/4)))
    verify_geometry((points,cap),(enclose(points),cap),angles_for(cap))
    assert REAL.gt(fold_cosine(5,3,3),fold_cosine(10,6,3))
    return dict(type=code(cap), faces=cap, vertices=len(points), facets=len(cap),
                strict_support_and_angles=True, construction='pentagonal pyramid on a clipped pentagonal antiprism')


def check():
    split = [f for size in range(2,5) for f in combinations_with_replacement(LABELS,size)
             if angle(10)<sum(map(angle,f))<1]
    assert split==[(3,4),(3,5)]
    assert fold_cosine(10,3,4)!=fold_cosine(10,3,5)
    for k in (4,5):
        assert REAL.gt(fold_cosine(10,3,k),0) and REAL.gt(fold_cosine(10,k,3),0)
    record = read('parquet-c20-direct-caps.json')
    assert record['complete'] and record['distinct_closed_types']==27
    options = []
    for row in record['rows']:
        for root,model in row['realized'].items():
            options.append(dict(marked_cap=root, fan=row['pair'], **prism_skirt(model)))
    assert len(options)==len({r['type'] for r in options})==27
    return dict(seed=10, ordinary=LABELS,
                rectangle_belt=dict(fan=(4,4),single_face='decagonal prism',split_fans=split,
                                    nonfamily_types=len(options),models=options),
                triangle_hexagon_belt=dict(fan=(3,6),example=pyramid_cap()))


if __name__=='__main__':
    with ctx.workprec(192):
        data = check()
    save(OUT/'parquet-c10-collar.json',data)
    print(len(data['rectangle_belt']['models']),data['triangle_hexagon_belt']['example']['type'])
