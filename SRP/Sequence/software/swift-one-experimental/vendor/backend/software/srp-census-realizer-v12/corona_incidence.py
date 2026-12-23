"""Face-incidence recognizer shared by the portfolio and the v12 seed constructor."""
from itertools import combinations


def _edge(face, a, b):
    return any({x, y} == {a, b} for x, y in zip(face, face[1:] + face[:1]))


def corona_patterns(faces):
    """Find all verified six-face 5/5/n coronas for n=5,6,7.

    Each returned frame has pentagons AB and AC, a polygon BC, and three
    outer triangles. All face and vertex identifications are checked.
    """
    faces = [list(f) for f in faces]
    sets = list(map(set, faces))
    triangles = {frozenset(f): i for i, f in enumerate(faces) if len(f) == 3}
    pentagons = [i for i, f in enumerate(faces) if len(f) == 5]
    large = [i for i, f in enumerate(faces) if len(f) in (5, 6, 7)]
    answer = {}
    for p1, p2 in combinations(pentagons, 2):
        common = sets[p1] & sets[p2]
        if len(common) != 1:
            continue
        A = next(iter(common))
        for p3 in large:
            if p3 in (p1, p2):
                continue
            ab, ac = sets[p1] & sets[p3], sets[p2] & sets[p3]
            if len(ab) != 1 or len(ac) != 1:
                continue
            B, C = next(iter(ab)), next(iter(ac))
            if len({A, B, C}) != 3:
                continue
            frames = [(p1, A, B), (p2, A, C), (p3, B, C)]
            if not all(_edge(faces[i], a, b) for i, a, b in frames):
                continue
            # The other edge at each base endpoint identifies the outer triangle.
            neighbors = {}
            for fi, a, b in frames:
                f = faces[fi]
                for u, base_other in [(a, b), (b, a)]:
                    j = f.index(u)
                    outgoing = {f[j-1], f[(j+1) % len(f)]} - {base_other}
                    assert len(outgoing) == 1
                    neighbors[fi, u] = next(iter(outgoing))
            ts = []
            for v, pa, pb, other in [(A, p1, p2, p3), (B, p1, p3, p2), (C, p2, p3, p1)]:
                t = frozenset((v, neighbors[pa, v], neighbors[pb, v]))
                ti = triangles.get(t)
                if ti is None or sets[ti] & sets[other]:
                    break
                ts.append(ti)
            if len(ts) != 3 or len(set(ts)) != 3:
                continue
            if any(sets[a] & sets[b] for a, b in combinations(ts, 2)):
                continue
            chosen = tuple(sorted((p1, p2, p3, *ts)))
            if len(set(chosen)) != 6:
                continue
            all_vertices = set.union(*(sets[i] for i in chosen))
            expected = sum(len(faces[i]) for i in (p1, p2, p3)) - 3
            if len(all_vertices) != expected:
                continue
            record = dict(face_indices=list(chosen), polygon_faces=[p1, p2, p3],
                          triangle_faces=ts, base_vertices=[A, B, C],
                          central_triangle_index=triangles.get(frozenset((A, B, C))),
                          polygon_sizes=[5, 5, len(faces[p3])],
                          vertex_labels=sorted(all_vertices))
            # Equivalent gauges do not need duplicate enumeration.
            answer.setdefault(chosen, record)
    return sorted(answer.values(), key=lambda p: (p['central_triangle_index'] is None,
                  p['central_triangle_index'] if p['central_triangle_index'] is not None else -1,
                  p['face_indices']))


