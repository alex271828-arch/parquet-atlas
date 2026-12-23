"""Exact cyclic-interface inference shared by open arcs and closed belts.

Five distinct edge bisectors determine a degree-two trigonometric polynomial.
This is a metric theorem, not recognition by census id, approximate symmetry,
polygon size, or a guessed pose. Unsupported hypotheses return None.
"""
from collections import defaultdict
from itertools import combinations, product
import sympy as S

from .arithmetic import ExactArithmetic, Undecided, encode_scalar


def _circle(points, labels, a):
    """The unique circle through a noncollinear triple; verify every point."""
    ps = [points[v] for v in labels]
    origin = ps[0]
    for p, q in combinations(ps[1:], 2):
        u, v = a.sub(p, origin), a.sub(q, origin)
        uu, vv, uv = a.dot(u,u), a.dot(v,v), a.dot(u,v)
        det = a.simplify(uu*vv-uv*uv)
        if a.sign(det) <= 0:
            continue
        cu = a.simplify(vv*(uu-uv)/(2*det))
        cv = a.simplify(uu*(vv-uv)/(2*det))
        center = tuple(a.simplify(o+cu*x+cv*y) for o,x,y in zip(origin,u,v))
        normal = a.cross(u,v)
        radials = [a.sub(p,center) for p in ps]
        radius2 = a.simplify(a.dot(radials[0],radials[0]))
        if a.sign(radius2) <= 0:
            return None
        if any(not a.equal(a.dot(r,normal),0) or
               not a.equal(a.dot(r,r),radius2) for r in radials):
            return None
        # A centered two-vector normal avoids the larger circumcenter-chart
        # scale in later height radicals; its sign is immaterial.
        normal = next(a.cross(r,s) for r,s in combinations(radials,2)
                      if a.sign(a.dot(a.cross(r,s),a.cross(r,s))) > 0)
        return dict(center=center, normal=normal, radius_squared=radius2,
                    radials=radials)
    return None


def _edge_groups(faces, fixed, moving):
    """Candidate path/cycle incidence; all additional constraints remain active."""
    by_edge = {}
    for face in faces:
        fs = set(face)
        if len(face) != 3 or len(fs) != 3 or not fs <= fixed | moving:
            continue
        av, bv = fs & fixed, fs & moving
        if len(av) == 2 and len(bv) == 1:
            edge, other = frozenset(av), next(iter(bv))
            if edge in by_edge and by_edge[edge] != other:
                return []
            by_edge[edge] = other
    neighbors = defaultdict(set)
    for edge in by_edge:
        u,v = sorted(edge)
        neighbors[u].add(v); neighbors[v].add(u)
    groups, unused = [], set(neighbors)
    while unused:
        todo, reached = [min(unused)], set()
        while todo:
            v = todo.pop()
            if v in reached:
                continue
            reached.add(v); todo.extend(neighbors[v]-reached)
        unused -= reached
        edges = sorted((tuple(sorted(e)) for e in by_edge if e <= reached))
        if len(edges) >= 5 and all(len(neighbors[v]) <= 2 for v in reached):
            groups.append([(edge,by_edge[frozenset(edge)]) for edge in edges])
    return groups


def recognize(faces, fixed_points, moving_points, arithmetic=None):
    """Infer a complete finite relative-pose bank from five cyclic bisectors.

    Equal unit chords on one circle and five corresponding points on another
    suffice; no complete polygon, closed annulus, or global vertex cover is
    needed. Every midpoint and source-point Gram identity is checked exactly.
    Returned relations are internal exact objects, not serialized proofs.
    """
    a = arithmetic or ExactArithmetic()
    if set(fixed_points) & set(moving_points):
        return None
    groups = _edge_groups(faces,set(fixed_points),set(moving_points))
    if not groups:
        return None
    try:
        # Circle fitting creates rational combinations of the interface's
        # radicals. Interior vertices need no field extension for recognition.
        boundary = {v:fixed_points[v] for group in groups for edge,_ in group for v in edge}
        boundary.update({v:moving_points[v] for group in groups for _,v in group})
        a.prepare_field(boundary)
        for group in groups:
            fixed_labels = sorted({v for edge,_ in group for v in edge})
            moving_labels = [v for _,v in group]
            if len(set(moving_labels)) != len(moving_labels):
                continue
            fixed = _circle(fixed_points,fixed_labels,a)
            moving = _circle(moving_points,moving_labels,a)
            if fixed is None or moving is None:
                continue
            mids = [tuple(a.simplify((fixed_points[u][k]+fixed_points[v][k])/2-fixed['center'][k])
                          for k in range(3)) for (u,v),_ in group]
            h2 = a.simplify(fixed['radius_squared']-S.Rational(1,4))
            if a.sign(h2) <= 0:
                continue
            if any(not a.equal(a.dot(a.sub(fixed_points[u],fixed_points[v]),
                                      a.sub(fixed_points[u],fixed_points[v])),1)
                   for (u,v),_ in group):
                continue
            if any(not a.equal(a.dot(m,m),h2) for m in mids):
                continue
            if any(a.equal(a.dot(a.sub(u,v),a.sub(u,v)),0) for u,v in combinations(mids,2)):
                continue
            r2 = moving['radius_squared']
            source = moving['radials']
            if any(not a.equal(h2*a.dot(source[i],source[j]),r2*a.dot(mids[i],mids[j]))
                   for i in range(len(group)) for j in range(i,len(group))):
                continue
            pair = next(((i,j) for i,j in combinations(range(len(group)),2)
                         if a.sign(a.dot(a.cross(source[i],source[j]),
                                         a.cross(source[i],source[j]))) > 0),None)
            if pair is None:
                continue
            # Reuse one circle-radius/apothem radical. Introducing separate
            # roots for their product and quotient needlessly complicates the
            # same number field and later contact equalities.
            radius = a.simplify(S.sqrt(r2))
            apothem = S.sqrt(h2)
            radial_product = radius*apothem
            height_constant = a.simplify(1-fixed['radius_squared']-r2)
            heights = []
            for sign in (1,-1):
                height2 = height_constant+2*sign*radial_product
                hs = a.sign(height2)
                if hs >= 0:
                    heights.append(dict(radial_sign=sign,height_squared=height2,
                                        height_signs=(-1,1) if hs else (0,)))
            return dict(fixed=fixed,moving=moving,midpoints=mids,
                        moving_labels=moving_labels,basis_indices=pair,
                        apothem_squared=h2,moving_radius=radius,apothem=apothem,
                        height_constant=height_constant,heights=heights,sample_count=len(group),
                        source_edges=[list(edge) for edge,_ in group])
    except Undecided:
        return None
    return None


def proof(interface):
    return dict(method='Five cyclic edge-bisector identities',exhaustive=True,
                samples=interface['sample_count'],source_edges=interface['source_edges'],
                moving_labels=interface['moving_labels'],
                branches=[dict(radial_sign=b['radial_sign'],
                               height_squared_exact=encode_scalar(b['height_squared']))
                          for b in interface['heights']],
                reference='docs/REGULAR-DOCKING.txt')


def place(interface, fixed_points, moving_points, distances, coincidences=(), arithmetic=None):
    """Enumerate all inferred SO(3) poses and enforce EVERY pair constraint."""
    a = arithmetic or ExactArithmetic()
    i,j = interface['basis_indices']
    source = interface['moving']['radials']
    u,v = source[i],source[j]
    normal = a.cross(u,v)
    uu,vv,uv = a.dot(u,u),a.dot(v,v),a.dot(u,v)
    det = a.simplify(uu*vv-uv*uv)
    mids = interface['midpoints']
    r2 = interface['moving']['radius_squared']; h2=interface['apothem_squared']
    fixed_center=interface['fixed']['center']; moving_center=interface['moving']['center']
    fixed_normal=interface['fixed']['normal']; normal2=a.dot(fixed_normal,fixed_normal)
    radial_scale=interface['moving_radius']/interface['apothem']
    proven_distances={(v,label) for edge,label in zip(interface['source_edges'],interface['moving_labels']) for v in edge}
    poses=[]
    field_preparation=None
    for branch in interface['heights']:
        sg=branch['radial_sign']
        target_normal=tuple(a.simplify(r2/h2*x) for x in a.cross(mids[i],mids[j]))
        mapped={}
        for label,p in moving_points.items():
            d=a.sub(p,moving_center)
            du,dv=a.dot(d,u),a.dot(d,v)
            cu=a.simplify((du*vv-dv*uv)/det); cv=a.simplify((dv*uu-du*uv)/det)
            cw=a.simplify(a.dot(d,normal)/det)
            # Combine coefficients in the small input field before adjoining
            # the common radial root; the choice of in-plane basis must not
            # leave avoidable sums of algebraically identical radical terms.
            mapped[label]=tuple(S.factor_terms(
                sg*radial_scale*a.simplify(cu*x+cv*y)+a.simplify(cw*z))
                for x,y,z in zip(mids[i],mids[j],target_normal))
        # Proven by the full centered Gram identities, retaining shared radicals.
        mapped.update({label:tuple(sg*radial_scale*x for x in mid)
                       for label,mid in zip(interface['moving_labels'],mids)})
        scale=S.sqrt(a.simplify(interface['height_constant']/normal2)+
                     a.simplify(2*sg*interface['moving_radius']/normal2)*interface['apothem'])
        prepared_branch=False
        for height_sign in branch['height_signs']:
            placed={v:tuple(S.factor_terms(o+r+height_sign*scale*n)
                            for o,r,n in zip(fixed_center,radial,fixed_normal))
                    for v,radial in mapped.items()}
            if not prepared_branch:
                field_preparation=a.prepare_field({**fixed_points,**placed})
                prepared_branch=True
            # The construction theorem already proves the two unit tip
            # distances for every sampled edge. Check the requested value,
            # and compute coordinates only for constraints not so implied.
            if any(not a.equal(1,d2) if (u,v) in proven_distances else
                   not a.equal(a.dot(a.sub(fixed_points[u],placed[v]),
                                     a.sub(fixed_points[u],placed[v])),d2)
                   for u,v,d2 in distances):
                continue
            if any(not all(a.equal(x,y) for x,y in zip(fixed_points[u],placed[v]))
                   for u,v in coincidences):
                continue
            poses.append(dict(component_points={0:fixed_points,1:placed},
                              radial_sign=sg,belt_height_sign=height_sign))
    certificate=proof(interface)
    if field_preparation is not None:
        certificate['coordinate_field']=field_preparation
    return dict(status='finite' if poses else 'empty',complete=True,poses=poses,
                proof=certificate)


def triangle_obstruction(relations, arithmetic=None):
    """Exact generic compatibility of interface centers, axes and lengths.

    Only when both interface centers coincide within EACH of three bodies do
    the three lengths describe one center triangle. Squared cosine equations
    are necessary for every sign choice; an empty finite length bank excludes
    the cycle. Different centers, undecided signs, and longer cycles fall back
    to ordinary finite contractions / the collective pose solver.
    """
    a=arithmetic or ExactArithmetic()
    ids=sorted({v for edge in relations for v in edge})
    try:
        for triple in combinations(ids,3):
            edges=list(combinations(triple,2))
            if any(edge not in relations for edge in edges):
                continue
            local={}
            for v in triple:
                adjacent=[(edge,relations[edge]['fixed' if v==edge[0] else 'moving'])
                          for edge in edges if v in edge]
                if not all(a.equal(x,y) for x,y in zip(adjacent[0][1]['center'],adjacent[1][1]['center'])):
                    break
                local[v]=adjacent
            if len(local)!=3:
                continue
            possibilities=[relations[edge]['heights'] for edge in edges]
            viable=False
            for branches in product(*possibilities):
                lengths={edge:b['height_squared'] for edge,b in zip(edges,branches)}
                for v,adjacent in local.items():
                    (e1,f1),(e2,f2)=adjacent
                    opposite=next(edge for edge in edges if v not in edge)
                    x,y,z=lengths[e1],lengths[e2],lengths[opposite]
                    n,m=f1['normal'],f2['normal']
                    equation=(x+y-z)**2*a.dot(n,n)*a.dot(m,m)-4*x*y*a.dot(n,m)**2
                    if not a.equal(equation,0):
                        break
                else:
                    viable=True;break
            if not viable:
                return dict(method='Rigid-interface center triangle compatibility',
                            components=list(triple),
                            reason='No inferred center-distance combination satisfies the exact intrinsic axis-angle equations',
                            interfaces=[proof(relations[edge]) for edge in edges])
    except Undecided:
        return None
    return None
