"""Unmarked corner-labelled sphere maps, with reflection identified.

A dart starts at a corner and follows its face to the next corner. Its label
belongs to the starting vertex. Only the cyclic order on each face matters.
"""

from itertools import combinations


def _orient(faces):
    """Check incidences and orient adjacent faces oppositely along every edge."""
    edges = {}
    vertices = []
    for i, face in enumerate(faces):
        ring = [v for v, k in face]
        vertices.append(set(ring))
        if len(ring) < 3 or len(vertices[i]) != len(ring):
            raise ValueError("a face must be a simple polygon")
        if any(type(k) is not int or k < 3 for v, k in face):
            raise ValueError("corner labels must be integers at least three")
        for u, v in zip(ring, ring[1:] + ring[:1]):
            edges.setdefault(frozenset((u, v)), []).append((i, u))

    dual = [[] for _ in faces]
    shared = {}
    for edge, uses in edges.items():
        if len(uses) != 2:
            raise ValueError("each edge needs precisely two incident faces")
        (i, u), (j, v) = uses
        shared[i, j] = edge
        dual[i].append((j, u == v))
        dual[j].append((i, u == v))

    # Two distinct maximal faces can meet only in a vertex or a common edge.
    for i, j in combinations(range(len(faces)), 2):
        common = vertices[i] & vertices[j]
        if len(common) > 1 and common != shared.get((i, j)):
            raise ValueError("improper face intersection")
    if not faces or len(set.union(*vertices)) - len(edges) + len(faces) != 2:
        raise ValueError("Euler characteristic must equal two")

    flip = {0: False}
    queue = [0]
    for i in queue:
        for j, same in dual[i]:
            want = flip[i] ^ same
            if j not in flip:
                flip[j] = want
                queue.append(j)
            elif flip[j] != want:
                raise ValueError("inconsistent orientation")
    if len(flip) != len(faces):
        raise ValueError("disconnected face map")
    return [face[::-1] if flip[i] else face for i, face in enumerate(faces)]


def _darts(faces):
    labels, following, edges = [], [], {}
    for face in faces:
        base = len(labels)
        for i, (v, k) in enumerate(face):
            j = (i + 1) % len(face)
            edges[v, face[j][0]] = base + i
            labels.append(k)
            following.append(base + j)
    twin = [edges[v, u] for u, v in edges]

    # The permutation next after twin goes around a single vertex.
    # Each vertex needs exactly one cycle, containing at least three darts.
    unseen = set(range(len(labels)))
    seen_vertices = set()
    for (v, _), d in edges.items():
        if d not in unseen:
            continue
        if v in seen_vertices:
            raise ValueError("disconnected vertex link")
        seen_vertices.add(v)
        degree = 0
        while d in unseen:
            unseen.remove(d)
            degree += 1
            d = following[twin[d]]
        if degree < 3:
            raise ValueError("a vertex needs at least three incident faces")
    return labels, following, twin


def _traverse(labels, following, twin, root, best):
    """Number darts on discovery, exploring the face successor before the twin."""
    index = [-1] * len(labels)
    index[root] = 0
    queue, rows = [root], []
    tied = best is not None
    for i, d in enumerate(queue):
        a, b = following[d], twin[d]
        for e in (a, b):
            if index[e] < 0:
                index[e] = len(queue)
                queue.append(e)
        row = (labels[d], index[a], index[b])
        if tied and row > best[i]:
            return best
        tied = tied and row == best[i]
        rows.append(row)
    return tuple(rows)


def canonical(faces):
    """Return the least full tuple of (label, next, twin) rows.

    Each face is a cycle of (vertex, label) pairs. Vertex names are hashable.
    Input cycles may be reversed independently. Incidence is checked here,
    while angle budgets, allowed words and realizability are separate tests.

    An isomorphism fixes the traversal once its root and orientation are given.
    Conversely, identical rows identify every corner and both permutations.
    Only a dart carrying the minimum label can start the least traversal.
    """
    oriented = _orient([tuple(face) for face in faces])
    best = None
    for cycles in (oriented, [face[::-1] for face in oriented]):
        labels, following, twin = _darts(cycles)
        minimum = min(labels)
        for d, k in enumerate(labels):
            if k == minimum:
                best = _traverse(labels, following, twin, d, best)
    return best


def standard(kind, n):
    """Canonical code of the prism, antiprism, end or middle of order n."""
    if type(n) is not int or n < 3:
        raise ValueError("the order must be an integer at least three")
    if kind not in ("prism", "antiprism", "end", "middle"):
        raise ValueError("unknown standard family")
    m = 2 * n if kind == "middle" else n
    k = 2 * n if kind in ("end", "middle") else n
    a, b = range(m), range(m, m + k)
    faces = [[(v, m) for v in a], [(v, k) for v in b]]

    def side(vertices, labels):
        faces.append(tuple(zip(vertices, labels, strict=True)))

    for i in a:
        j = (i + 1) % m
        if kind == "prism":
            side((i, j, b[j], b[i]), (4,) * 4)
        elif kind == "antiprism":
            side((i, j, b[i]), (3,) * 3)
            side((i, b[i], b[i - 1]), (3,) * 3)
        elif kind == "end":
            # The plane cuts the two oblique edges incident to each apex.
            side((i, j, b[2*i + 1], b[2*i]), (3, 3, 6, 6))
            side((i, b[2*i], b[2*i - 1]), (3,) * 3)
        else:
            # Between the two section planes, long and short bases alternate.
            word = (3, 3, 6, 6) if i % 2 == 0 else (6, 6, 3, 3)
            side((i, j, b[j], b[i]), word)
    return canonical(faces)


def two_cut(n):
    """Two-cut antiprism of order n. The opposite rings have 2n vertices each."""
    if type(n) is not int or n < 6:
        raise ValueError("use an integer order at least 6")
    return standard("middle", n)
