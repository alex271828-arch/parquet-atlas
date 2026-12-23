"""Pairs of reflected three-sphere placements in a polygon/triangle hinge."""
from .panel_plans import FacePatch, oriented, rooted_faces


def cap_candidates(patch, u, v, tip, base):
    # The two three-sphere anchor triples must be reflection images in the
    # seed frame, with matching squared radii. The first cap touches the tip.
    unit_neighbors = {w for w, r in patch.distances[tip].items() if r == 1}
    candidates = unit_neighbors - set(base) - {tip}
    for x in candidates & patch.distances[u].keys() & patch.distances[base[-1]].keys():
        radii = patch.distances[x][u], patch.distances[x][base[-1]]
        for y in candidates & patch.distances[v].keys() & patch.distances[base[2]].keys():
            if x == y or (patch.distances[y][v], patch.distances[y][base[2]]) != radii:
                continue
            for apex in unit_neighbors & patch.distances[x].keys() & patch.distances[y].keys():
                if apex in {x, y, tip} or apex in base:
                    continue
                if patch.distances[x][apex] == patch.distances[y][apex] == 1:
                    yield (x, y, apex)


def candidate_views(patch):
    # Prefer a local triangle that already distinguishes tip, cap and common
    # neighbor. Both cap choices are tried. Rooted traversal makes all later
    # tie-breaking independent of input labels, face order and cyclic starts.
    triangles = {frozenset(f):i for i,f in enumerate(patch.faces) if len(f)==3}
    views = {}
    for edge, adjacent in patch.edges.items():
        if len(adjacent) != 2:
            continue
        a, b = sorted(adjacent, key=lambda i: -len(patch.faces[i]))
        if len(patch.faces[a]) < 4 or len(patch.faces[b]) != 3:
            continue
        if patch.face_sets[a] & patch.face_sets[b] != set(edge):
            continue
        u, v = edge
        base = oriented(patch.faces[a],u,v)
        tip, = patch.face_sets[b] - {u,v}
        for x,y,apex in cap_candidates(patch,u,v,tip,base):
            for cap,side,other in ((x,u,v),(y,v,u)):
                root = triangles.get(frozenset((tip,apex,cap)))
                if root is None:
                    root, first, second = a, side, other
                else:
                    first, second = tip, apex
                cycles,labels,face_ids = rooted_faces(patch,root,first,second)
                ia,ib = face_ids.index(a),face_ids.index(b)
                key = (-len(base),cycles,ia,ib)
                views.setdefault(key,(cycles,labels,face_ids,ia,ib))
    for key in sorted(views):
        yield views[key]


def chart_plans(patch):
    for cycles,labels,face_ids,a,b in candidate_views(patch):
        working = FacePatch([list(row) for row in cycles],list(range(len(cycles))))
        edge = sorted(working.face_sets[a] & working.face_sets[b])
        u,v = edge
        base = oriented(working.faces[a],u,v)
        tip, = working.face_sets[b] - set(edge)
        _, steps, supplying = working.build(a,b)
        spheres = {row[1]: (pos,dict(zip(row[2:5],row[5:8])))
                   for pos,(row,_) in enumerate(steps) if row[0]==3}
        for x,y,apex in sorted(cap_candidates(working,u,v,tip,base)):
            if x not in spheres or y not in spheres or apex not in spheres:
                continue
            if set(spheres[x][1]) != {u,tip,base[-1]} or set(spheres[y][1]) != {v,tip,base[2]}:
                continue
            if spheres[apex][1] != {x:1,y:1,tip:1}:
                continue
            if spheres[apex][0] <= max(spheres[x][0],spheres[y][0]):
                continue
            first,second = sorted((x,y),key=lambda w:spheres[w][0])
            yield (face_ids[a],face_ids[b],edge,(first,second,tip,apex),steps,
                   sorted(face_ids[i] for i in supplying),labels)
            break  # A single valid rule suffices for this construction.


