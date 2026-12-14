"""Realize angular rims by selecting cupolas and shallow dodecahedron edge bevels."""
from collections import Counter
from itertools import combinations

from parquet_f_cap_witnesses import add, cross, dot, scale, sub, verify_geometry
from parquet_hp_outer import ball
from parquet_mixed_chains import REAL, trig
from parquet_rim8_control_closures import read_mark
from parquet_rim8_incidence import reverse_arc
from parquet_sixty_ncap_witnesses import bevel, platonic


def subsets(items):
    return (p for k in range(len(items)+1) for p in combinations(items,k))


def regular_parent():
    old, graph, pentagons = platonic(10)
    phi = (1+REAL(5).sqrt())/2
    t = 1/(2+phi)
    points, ids = [], {}
    for a in graph:
        for b in sorted(graph[a]):
            ids[a,b] = len(points)
            points.append(add(old[a],scale(sub(old[b],old[a]),t)))
    faces = [([ids[a,b] for b in sorted(graph[a])], (3,)*3) for a in graph]
    for p in pentagons:
        ring = [ids[a,b] for j,a in enumerate(p) for b in (p[j-1],p[(j+1)%5])]
        faces.append((ring,(10,)*10))
    edges = {(a,b):(ids[a,b],ids[b,a]) for a in graph for b in sorted(graph[a]) if a < b}
    seed_edges = [e for e in edges if 0 in e]
    return points, faces, edges, seed_edges


def add_cupolas(points, faces, selected):
    points = list(points)
    result = []
    for j,(ring,word) in enumerate(faces):
        if j not in selected:
            result.append((ring,word))
            continue
        center = tuple(sum(points[v][k] for v in ring)/10 for k in range(3))
        normal = scale(center,1/dot(center,center).sqrt())
        edge = sub(points[ring[1]],points[ring[0]])
        side = dot(edge,edge).sqrt()
        # Each triangle is on an old edge remnant (odd side of the decagon).
        mids = [scale(add(points[ring[i]],points[ring[(i+1)%10]]), REAL(1)/2)
                for i in range(1,10,2)]
        apothem = dot(sub(mids[0],center),sub(mids[0],center)).sqrt()
        radius = side/(2*((1+trig(5, True)[0])/2).sqrt())
        height = (3*side**2/4-(apothem-radius)**2).sqrt()
        top = []
        for m in mids:
            top.append(len(points))
            points.append(add(add(center,scale(normal,height)),scale(sub(m,center),radius/apothem)))
        result.append((top,(5,)*5))
        for k in range(5):
            a,b,c = (ring[(2*k+i)%10] for i in range(3))
            result.append(([b,c,top[k]],(3,)*3))
            result.append(([a,b,top[k],top[k-1]],(4,)*4))
    return points,result


def checked_model(points,faces,edges):
    points, faces = bevel(points,faces,edges)
    labels = {k for _,w in faces for k in w}
    angles = {120//k:(-trig(k,True)[0],trig(k,True)[1]) for k in labels}
    verify_geometry((points,faces),([tuple(map(ball,p)) for p in points],faces),angles)
    assert len(points)-sum(len(r) for r,_ in faces)//2+len(faces)==2
    return read_mark(faces,0,n=10)[0]


def witness_rims(paths, by_path):
    points, faces, edges, seed = regular_parent()
    required = [edges[e] for e in seed[:2]]
    u = ((3,10),(10,3))
    d = ((6,4),(4,6))
    q = ((3,4,3),(3,4,3))
    seed_panels = {j for j,(r,w) in enumerate(faces) if w==(10,)*10 and set(r)&set(faces[0][0])}
    visible = {}
    for e,remnant in edges.items():
        if e in seed:
            continue
        _, fs = bevel(points,faces,[*required,remnant])
        arcs = read_mark(fs,0,n=10)[0]
        positions = [(i,j) for i,arc in enumerate(arcs) for j in range(3) if arc[2*j:2*j+2]==d]
        if positions:
            (pos,) = positions
            neighbor, = (j for j,(r,w) in enumerate(faces) if w==(10,)*10
                         and j not in seed_panels and set(remnant)<=set(r))
            visible[pos] = (remnant,neighbor)
    assert len(visible)==9 and len(seed_panels)==3
    seats = sorted({n for _,n in visible.values()})
    assert len(seats)==6
    by_rim, sizes = {}, Counter()
    for caps in subsets(seats):
        if any(set(faces[a][0]) & set(faces[b][0]) for a,b in combinations(caps,2)):
            continue
        sizes[len(caps)] += 1
        free = sorted(pos for pos,(_,neighbor) in visible.items() if neighbor not in caps)
        parent, panels = add_cupolas(points,faces,caps)
        for selected in subsets(free):
            words = tuple(sum((q if visible[i,j][1] in caps else d if (i,j) in selected else u
                               for j in range(3)), ()) for i in range(3))
            canonical = min(words,tuple(reverse_arc(p) for p in reversed(words)))
            indices = tuple(paths.index(p)+1 for p in canonical)
            beveled = required+[visible[pos][0] for pos in selected]
            if not selected or len(selected)==len(free):
                assert checked_model(parent,panels,beveled) == words
            if indices not in by_rim:
                _, actual_faces = bevel(parent,panels,beveled)
                actual, intervals, corners = read_mark(actual_faces,0,canonical!=words,n=10)
                assert actual == canonical
                assignment_ids = []
                for i,path in enumerate(actual):
                    start = 6*i
                    strips = tuple(w for _,w in intervals[start:start+5])
                    vertex_words = tuple(c[1][:1]+c[1][:0:-1] if c else ()
                                         for c in corners[start:start+6])
                    assignment_ids.append(1+by_path[path].index((strips,vertex_words)))
                by_rim[indices] = {"cupola_face_ids":caps, "beveled_free_positions":selected,
                                   "oriented_strip_assignment_ids":assignment_ids}
    return {"support_checked_cupola_sets_by_size":dict(sorted(sizes.items())),
            "seed_bevels":required, "distinct_rims":len(by_rim),
            "models_by_rim":[{"rim":r,**by_rim[r]} for r in sorted(by_rim)]}
