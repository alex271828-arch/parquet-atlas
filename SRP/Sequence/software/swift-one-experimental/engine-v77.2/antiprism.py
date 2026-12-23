"""All labeled unit antiprism placements up to isometry, for n >= 5."""
from collections import Counter


def _edges(cycle):
    return [frozenset((v, cycle[(i + 1) % len(cycle)])) for i, v in enumerate(cycle)]


def _rings(faces):
    """Recover A_i and B_i with B_i on the triangle along A_i A_(i+1)."""
    if not isinstance(faces, (list, tuple)):
        return None
    caps, triangles = [], []
    for face in faces:
        if (not isinstance(face, (list, tuple)) or len(face) < 3
                or any(type(v) is not int for v in face) or len(set(face)) != len(face)):
            return None
        if len(face) == 3:
            triangles.append(frozenset(face))
        else:
            caps.append(tuple(face))
    if len(caps) != 2:
        return None
    a, top = sorted(caps, key=min)
    n = len(a)
    if n < 5 or len(top) != n or len(triangles) != 2*n or not set(a).isdisjoint(top):
        return None

    # Fix the gauge independently of face order, starting corners and winding.
    start = a.index(min(a))
    a = a[start:] + a[:start]
    if a[-1] < a[1]:
        a = a[:1] + a[:0:-1]
    base = set(a)
    apex = {}
    for triangle in triangles:
        edge = triangle & base
        if len(edge) == 2:
            if edge in apex:
                return None
            apex[edge], = triangle - base
    edges = _edges(a)
    if set(apex) != set(edges):
        return None
    b = tuple(apex[edge] for edge in edges)
    if set(b) != set(top) or set(_edges(b)) != set(_edges(top)):
        return None
    # Compare the complete multiset, including the triangles along the top rim.
    expected = Counter(edge | {b[i]} for i, edge in enumerate(edges))
    expected.update(frozenset((b[i-1], a[i], b[i])) for i in range(n))
    if Counter(triangles) != expected:
        return None
    return a, b


def poses(faces):
    """Return one exact pose in the given normalized labels, or None to defer.

    The caller checks admissibility and publishes proper-motion classes.
    See antiprism.md for the coverage argument.
    """
    rings = _rings(faces)
    if rings is None:
        return None
    import runtime
    from algebraic import cosine, sine

    a, b = rings
    n = len(a)
    one = runtime.A(1)
    radius = one / (2*sine(1, n))
    height = (one - one / (2 + 2*cosine(1, n))).sqrt()
    points = {}
    for parity, ring, z in ((0, a, runtime.A()), (1, b, height)):
        for i, v in enumerate(ring):
            k = 2*i + parity
            points[v] = (radius*cosine(k, n), radius*sine(k, n), z)
    return [points]
