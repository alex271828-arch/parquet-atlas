"""A second unit-metric obstruction when the alternate hull has nonunit edges.

Replay the intrinsic flips and interval proof. Look for a genuine edge
whose certified squared length omits one. No metric approximations are used
in this comparison.
"""


def verify(u, code, hint):
    import numpy as np
    from flint import ctx

    assert all(k in (3, 4, 5) for k, _, _ in code)
    t = u.CoreTopology(code)
    faces, ids = u.source(t)
    assert all(all(t.label[d] == len(f) for d in f) for f in t.faces)
    n = len(ids)
    for name, size in [("flips", 4), ("flat", 2)]:
        for row in hint[name]:
            assert len(row) == size and all(type(i) is int and 0 <= i < n for i in row)
    cuts = list(map(tuple, hint["flips"]))
    flat_edges = set(map(tuple, hint["flat"]))
    assert len(flat_edges) == len(hint["flat"])
    x = np.asarray(hint["xyz"], dtype=float)
    assert x.shape == (n, 3) and np.isfinite(x).all()

    with ctx.workprec(128):
        triangles, squares, tags, owner = u.intrinsic(faces, cuts)
        assert len(squares) == 3 * n - 6 and flat_edges <= squares.keys()
        # An uncreased triangle complex must be exactly an original face,
        # with every one of its diagonals marked flat and no side marked.
        flat = set()
        for triangle in triangles:
            if any(set(e) <= set(triangle) for e in flat_edges):
                j = owner[frozenset(triangle)]
                assert j >= 0
                flat.add(j)
        for j in flat:
            f = faces[j]
            sides = {u.edge(a, b) for a, b in zip(f, f[1:] + f[:1])}
            assert all(tags[e] == "1" and e not in flat_edges for e in sides)
            inner = {e for e in squares if set(e) <= set(f)} - sides
            assert len(inner) == len(f) - 3 and inner <= flat_edges
            assert sum(v == j for v in owner.values()) == len(f) - 2
        for e in flat_edges:
            del squares[e]
            del tags[e]
        assert any(d < 1 or d > 1 for d in squares.values())

        # The symmetry frame keeps each uncreased face planar. Check every
        # supporting plane strictly against all other vertices and each
        # original flat polygon strictly against its own oriented sides.
        y, matrix, equations = u.frame(t, ids, faces, sorted(flat), squares, tags, x)
        p = u.interval(y, matrix, equations, squares)
        for a, b, c in triangles:
            j = owner[frozenset((a, b, c))]
            support = faces[j] if j in flat else (a, b, c)
            normal = np.cross(p[b] - p[a], p[c] - p[a])
            assert all(normal @ (p[a] - p[i]) > 0 for i in range(n) if i not in support)
        for j in flat:
            f = faces[j]
            a, b, c = f[:3]
            normal = np.cross(p[b] - p[a], p[c] - p[a])
            for a, b in zip(f, f[1:] + f[:1]):
                assert all(
                    normal @ np.cross(p[b] - p[a], p[c] - p[a]) > 0
                    for c in f
                    if c not in (a, b)
                )
    return True
