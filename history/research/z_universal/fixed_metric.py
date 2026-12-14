"""Strict supporting coordinates at one exact positive closed-face length vector.

If a convex angular map has any realization, transport the chosen lengths
along its oriented old unit edge directions. Every face closes and the sphere
has zero first homology, so the vectors integrate to new vertex positions.
On the old normal fan they give the gradients of a homogeneous piecewise
linear support function. Its jumps across fan walls are positive multiples
of its old jumps. Hence it is convex with the same maximal cones. In
particular infeasibility at the chosen metric excludes the angular map.

Every within-face pair on this alphabet is an edge or crosses just one corner.
Its squared distance follows from the cosine law. These complete face metrics,
and strict supporting halfspaces for the given oriented facet cycles, suffice.
"""
from itertools import combinations


def decide(faces, geometry, timeout_ms=0, *, polynomial=True):
    h,z3 = geometry._backend()
    from hinge_lengths import decide as length_decision
    ok,record=length_decision(faces)
    if not ok:
        return dict(status='excluded', stage='positive face closure', certificate=record)
    S=z3.simplify
    e=geometry._edge
    t=S((z3.Sqrt(5)-1)/2) if any(f['type']=='P' for f in faces) else h.ZERO
    length={tuple(r['vertices']):S(z3.RealVal(r['a'])+t*z3.RealVal(r['b'])) for r in record['edges']}
    first=next(iter(length.values()))
    length={k:S(v/first) for k,v in length.items()}
    squared={k:S(v*v) for k,v in length.items()}
    for f in faces:
        ring=f['vertices']
        for j,v in enumerate(ring):
            a,b=ring[j-1],ring[(j+1)%len(ring)]
            u,w=length[e(a,v)],length[e(v,b)]
            value=S(u*u+w*w-2*u*w*h.COS[f['angles'][j]])
            old=squared.setdefault(e(a,b),value)
            if not h.truth(old==value):
                return dict(status='excluded',stage='incompatible fixed face chords',
                            pair=e(a,b),length_certificate=record)
        if any(e(a,b) not in squared for a,b in combinations(ring,2)):
            raise ValueError('incomplete face metric')
    oriented=geometry._oriented_faces(faces)
    rings=[r for r,_ in oriented]
    vertices=sorted({v for ring in rings for v in ring})
    from z3.z3num import Numeral
    from parquet_az345_resolve import walk
    status, positions, nodes=walk(rings,vertices,{k:Numeral(v) for k,v in squared.items()},256)
    if status=='excluded':
        return dict(status='excluded',stage='exhausted fixed-metric distance walk',
                    walk_nodes=nodes,length_certificate=record)
    if status=='realized':
        points={v:tuple(geometry._read_numbers([x.sexpr() for x in p],z3)) for v,p in positions.items()}
        return geometry._positive(faces,points,h,z3,'fixed-metric distance walk and verified strict supports')
    if not polynomial:
        return dict(status='unknown',stage='fixed-metric distance walk',walk_nodes=nodes)
    root,angles=max(oriented,key=lambda r:len(r[0]))
    a,b=root[:2]
    L=length[e(a,b)]
    pos={a:(h.ZERO,h.ZERO,h.ZERO),b:(L,h.ZERO,h.ZERO)}
    # Place the whole root facet with outward normal +z and its boundary CCW.
    for v in root[2:]:
        d=squared[e(a,v)]
        x=S((d+L*L-squared[e(b,v)])/(2*L))
        y=S(z3.Sqrt(S(d-x*x)))
        pos[v]=(x,y,h.ZERO)
    other=sorted({v for f in faces for v in f['vertices']}-set(root))
    pos.update({v:tuple(z3.Real(f'u_{j}_{k}') for k in range(3)) for j,v in enumerate(other)})
    solver=z3.SolverFor('QF_NRA')
    if timeout_ms:
        solver.set(timeout=timeout_ms)
    for (v,w),d in squared.items():
        delta=geometry._sub(pos[v],pos[w])
        solver.add(geometry._dot(delta,delta)==d)
    for v in other:
        bases=[p for p in root if e(p,v) in squared]
        if not bases:
            continue
        # Subtracting squared distances to two placed centers gives an
        # inexpensive linear equation in the unknown point's coordinates.
        p=bases[0]
        for q in bases[1:]:
            diff=geometry._sub(pos[q],pos[p])
            rhs=S(squared[e(p,v)]-squared[e(q,v)]+geometry._dot(pos[q],pos[q])-geometry._dot(pos[p],pos[p]))
            solver.add(2*geometry._dot(pos[v],diff)==rhs)
    for ring, _ in oriented:
        a,b,c=(pos[v] for v in ring[:3])
        normal=geometry._cross(geometry._sub(b,a),geometry._sub(c,a))
        for v in pos.keys()-set(ring):
            solver.add(geometry._dot(normal,geometry._sub(pos[v],a))<0)
    status=solver.check()
    if status==z3.unknown:
        return dict(status='unknown',stage='fixed-metric supporting coordinates',reason=solver.reason_unknown())
    if status==z3.unsat:
        return dict(status='excluded',stage='infeasible fixed-metric supporting coordinates',
                    solver=z3.get_version_string(),length_certificate=record)
    model=solver.model()
    points={v:tuple(model.eval(c,model_completion=True) for c in p) for v,p in pos.items()}
    return geometry._positive(faces,points,h,z3,'fixed metric and verified strict supports')
