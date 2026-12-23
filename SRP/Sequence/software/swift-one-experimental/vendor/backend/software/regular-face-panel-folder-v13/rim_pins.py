"""A fourth unit neighbor can fix a fold over a planar equilateral four-cycle.

Opposite sides of any regular square have parallel displacement vectors. Edges
perpendicular to the same direction stay within planes normal to that direction.
A connected chain of them proves coplanarity without a numerical rank test.
"""
from collections import defaultdict
from itertools import product


def key(a,b):
    return tuple(sorted((a,b)))


def square_triangle_pins(faces,seed_edges):
    """Find a necessary finite cosine/sine list for each seed or return None."""
    if not seed_edges:
        return [()], []
    neighbors = defaultdict(set)
    edge_faces = defaultdict(list)
    for face in faces:
        for i,a in enumerate(face):
            b = face[(i+1)%len(face)]
            neighbors[a].add(b)
            neighbors[b].add(a)
            edge_faces[key(a,b)].append(face)
    parallel = {e:e for e in edge_faces}
    def rep(e):
        while parallel[e] != e:
            parallel[e] = parallel[parallel[e]]
            e = parallel[e]
        return e
    squares = [f for f in faces if len(f)==4]
    for a,b,c,d in squares:
        for x,y in ((key(a,b),key(c,d)),(key(b,c),key(d,a))):
            parallel[rep(x)] = rep(y)
    perp = defaultdict(lambda:defaultdict(set))
    for f in squares:
        for i,a in enumerate(f):
            b,c = f[(i+1)%4],f[(i+2)%4]
            graph = perp[rep(key(a,b))]
            graph[b].add(c)
            graph[c].add(b)
            # The preceding side is perpendicular to the same direction.
            d = f[i-1]
            graph[a].add(d)
            graph[d].add(a)

    def coplanar_vertices(origin, normal):
        graph = perp[rep(key(*normal))]
        reached = {origin}
        stack = [origin]
        while stack:
            current = stack.pop()
            for vertex in graph[current]-reached:
                reached.add(vertex)
                stack.append(vertex)
        return reached

    from roots import z
    notices = []
    choices = []
    for a,b in seed_edges:
        incident = sorted(edge_faces[key(a,b)],key=len)
        sizes = [len(f) for f in incident]
        if sizes == [4,4]:
            # The two squares stand on sides a-u and a-v of a possible cyclic
            # equilateral rim, in the plane through a perpendicular to a-b.
            side = []
            for face in incident:
                i = face.index(a)
                side.append(next(v for v in (face[i-1],face[(i+1)%4]) if v!=b))
            u,v = side
            if u==v:
                return None
            plane = coplanar_vertices(a,(a,b))
            witness = next(((w,apex) for w in sorted((neighbors[u]&neighbors[v]&plane)-{a,b,u,v})
                            for apex in sorted(neighbors[a]&neighbors[u]&neighbors[v]&neighbors[w])),None)
            if witness is None:
                return None
            w,apex = witness
            notices.append(dict(edge=[a,b],ring=[a,u,w,v],pole=apex,normal_parallel_to=[a,b]))
            choices.append([(z.RealVal(0),z.RealVal(i)) for i in (-1,1)])
            continue
        if sizes != [3,4]:
            return None
        tri, square = incident
        apex, = set(tri)-{a,b}
        i = square.index(a)
        c = next(v for v in (square[i-1],square[(i+1)%4]) if v!=b)
        circle = coplanar_vertices(a,(a,c)) & neighbors[apex]
        if b not in circle:
            return None
        cycle = next(([a,b,u,v] for u in sorted((neighbors[b]&circle)-{a,b})
                      for v in sorted((neighbors[a]&neighbors[u]&circle)-{a,b,u})),None)
        if cycle is None:
            return None
        notices.append(dict(edge=[a,b],ring=cycle,pole=apex,normal_parallel_to=[a,c]))
        # The apex is above or below the center of the unit square.
        co = z.simplify(z.Sqrt(z.RealVal(2)/3))
        si = z.simplify(z.Sqrt(z.RealVal(1)/3))
        choices.append([(z.simplify(i*co),z.simplify(j*si)) for i in (-1,1) for j in (-1,1)])
    return list(product(*choices)),notices
