"""A fold plan covering every placement of an edge-connected closed face list.

Fix face 0 as a counterclockwise regular unit polygon in the xy plane. For a
child hinge u,v, let E=P_v-P_u, let N be the parent's oriented unit normal, and
let B=N cross E. A point of the child with template coordinates (a,b) relative
to its directed hinge (u,v) is placed at P_u+a*E+b*(c*B+s*N). The child normal
is E cross (c*B+s*N). For an n-gon, start the local template at u=(0,0) and
sum its unit edge vectors (cos(2kπ/n), sin(2kπ/n)) in cyclic order from k=0.
Every rigid placement sharing the hinge has exactly this form for one (c,s)
on the unit circle, including coplanar placements.

Gluing equal occurrences of each input vertex recovers precisely the metric
realizations: every actual placement supplies the angles, and every solution
places the prescribed rigid panels with the required shared vertices. The tree
can be large. This module plans equations, without solving or screening bodies.
"""
from collections import defaultdict, deque


def tree_plan(faces):
    """Compile a labeled metric equation plan, assuming a combinatorial sphere."""
    if not faces:
        raise ValueError("A nonempty face list is required")
    edges = defaultdict(list)
    for face_id, face in enumerate(faces):
        if len(face) < 3 or len(set(face)) != len(face):
            raise ValueError("Every face requires a simple cyclic list of at least three vertices")
        for i, u in enumerate(face):
            v = face[(i + 1) % len(face)]
            edges[frozenset((u, v))].append((face_id, i))
    neighbors = [[] for _ in faces]
    for sides in edges.values():
        if len(sides) != 2:
            raise ValueError("Each edge must occur in exactly two faces")
        (i, _), (j, _) = sides
        if i == j:
            raise ValueError("An edge cannot be glued to its own face")
        neighbors[i].append((j, sides[1][1]))
        neighbors[j].append((i, sides[0][1]))

    seen = {0}
    order = [0]
    queue = deque(order)
    hinges = []
    while queue:
        parent = queue.popleft()
        for child, corner in neighbors[parent]:
            if child in seen:
                continue
            face = faces[child]
            u, v = face[corner], face[(corner+1) % len(face)]
            hinges.append(dict(parent=parent, child=child, directed_edge=[u, v],
                               local_origin=corner, variable=len(hinges)))
            seen.add(child)
            order.append(child)
            queue.append(child)
    if len(seen) != len(faces):
        raise ValueError("The face adjacency graph must be connected")

    first = {}
    closures = []
    # Keep all the equalities, including those implemented by copying a hinge.
    # This makes correctness independent of an equation-redundancy test.
    for face_id in order:
        for j, label in enumerate(faces[face_id]):
            occurrence = [face_id, j]
            if label in first:
                closures.append(dict(vertex=label, first=first[label], occurrence=occurrence))
            else:
                first[label] = occurrence
    return dict(route="fold tree", status="planned", root_face=0, face_order=order,
                hinges=hinges, fold_count=len(hinges), vertex_equalities=closures,
                chart=dict(parameter_interval=[0,1], signs=[-1,1], r="1-t",
                           cosine="(r^2-t^2)/(r^2+t^2)", sine="sign*2*r*t/(r^2+t^2)"),
                global_search_complete=False)


def compile_tree(faces, plan):
    """Compile each additional face copy and glue it to its first labeled occurrences."""
    from compiler import FoldConstruction
    from hashlib import sha256
    import json

    class TreeConstruction(FoldConstruction):
        def place_face(self, fi, a, b, normal):
            shared = {v: self.pos.pop(v) for v in self.faces[fi] if v not in (a,b) and v in self.pos}
            super().place_face(fi,a,b,normal)
            for v,previous in shared.items():
                for first,other in zip(previous,self.pos[v]):
                    self.c.eq(first,other)
                self.pos[v]=previous

    rows=[dict(op='fold',from_face=h['parent'],to_face=h['child'],edge=h['directed_edge']) for h in plan['hinges']]
    schedule=dict(face=plan['root_face'],seed_folds=[r['edge'] for r in rows],witness=dict(steps=rows))
    system=TreeConstruction(faces,schedule)
    system.run()
    closures=system.closures()
    return dict(schema='srp-fold-tree-v1',faces_sha256=sha256(
                    json.dumps(faces,separators=(',',':')).encode()).hexdigest(),
                labels=system.labels,positions=[system.pos[i] for i in range(len(system.labels))],
                nodes=system.c.nodes,assertions=list(dict.fromkeys(system.c.assertions)),heights=[],
                seed_edges=system.seed_edges,corner_constants=system.corner_constants,closures=closures,
                scope='Dual spanning tree, complete circle of each face hinge, equality of repeated vertices.')
