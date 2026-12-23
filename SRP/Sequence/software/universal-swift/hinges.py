"""Minimum number of initially marked hinges for the three-unknown rule.

A vertex may mark all its remaining hinges as soon as at most three are
unknown. The number k describes this propagation rule, not the dimension of
the space of realizations. Everything here uses only the cyclic face lists.
"""

from functools import lru_cache
from itertools import combinations
from math import lcm


def _surface(faces):
    """Validate the polyhedral sphere and return its graph in dense labels."""
    if not isinstance(faces, (list, tuple)) or not faces:
        raise ValueError("Expected a nonempty list of face cycles")
    for face in faces:
        if not isinstance(face, (list, tuple)) or not 3 <= len(face) <= 11:
            raise ValueError("Expected face cycles with 3 to 11 sides")
        if any(type(v) not in (int, str) for v in face) or len(set(face)) != len(face):
            raise ValueError("Each face must have distinct integer or string labels")
    labels = sorted({v for f in faces for v in f}, key=lambda v: (type(v) is str, v))
    index = {v: i for i, v in enumerate(labels)}
    cycles = [tuple(index[v] for v in f) for f in faces]
    # Measure the face angles exactly in units of pi / unit.
    unit = lcm(*map(len, cycles))
    angles = [0] * len(labels)
    edges = {}
    diagonals = set()
    for i, f in enumerate(cycles):
        m = len(f)
        angle = unit - 2 * (unit // m)
        for j, v in enumerate(f):
            angles[v] += angle
            w = f[j - 1]
            e = (v, w) if v < w else (w, v)
            edges.setdefault(e, []).append((i, v < w))
        for a, b in combinations(range(m), 2):
            if b - a in (1, m - 1):
                continue
            pair = tuple(sorted((f[a], f[b])))
            if pair in diagonals:
                raise ValueError("Two faces share a diagonal")
            diagonals.add(pair)
    if not diagonals.isdisjoint(edges):
        raise ValueError("An edge coincides with a face diagonal")
    if any(a >= 2 * unit for a in angles):
        raise ValueError("Expected strictly positive angle defects")
    if len(labels) - len(edges) + len(cycles) != 2:
        raise ValueError("Expected Euler characteristic two")

    # Orient the faces consistently across edges, including reversed inputs.
    dual = [[] for _ in cycles]
    for uses in edges.values():
        if len(uses) != 2:
            raise ValueError("Each edge must belong to exactly two faces")
        (i, a), (j, b) = uses
        dual[i].append((j, a == b))
        dual[j].append((i, a == b))
    reverse = {0: False}
    queue = [0]
    for i in queue:
        for j, change in dual[i]:
            required = reverse[i] ^ change
            if j not in reverse:
                reverse[j] = required
                queue.append(j)
            elif reverse[j] != required:
                raise ValueError("Inconsistent orientation")
    if len(queue) != len(cycles):
        raise ValueError("Disconnected face map")

    links = [{} for _ in labels]
    for i, face in enumerate(cycles):
        f = face[::-1] if reverse[i] else face
        for j, v in enumerate(f):
            links[v][f[j - 1]] = f[(j + 1) % len(f)]
    for link in links:
        start = w = next(iter(link))
        seen = set()
        while w not in seen:
            seen.add(w)
            w = link[w]
        if w != start or len(seen) != len(link) or len(link) < 3:
            raise ValueError("Expected one simple cycle in each vertex link")
    return labels, [frozenset(link) for link in links]


def _peel(adj, active):
    """Remove every free vertex, leaving the unique residual 4-core."""
    live = set(active)
    order = [v for v in sorted(live) if len(adj[v] & live) <= 3]
    for v in order:
        live.remove(v)
        for w in sorted(adj[v] & live):
            if len(adj[w] & live) == 3:
                order.append(w)
    return frozenset(live), order


def _minimum(adj):
    """Search by the first paid vertex, without enumerating edge subsets.

    Free steps may always be performed first. In a nonempty core, any
    successful marking must pay at least d(v)-3 seeds at its first vertex v.
    Conversely any d(v)-3 of those edges suffice to remove v. This leaves
    exactly the induced graph without v, independent of which edges were
    paid. Applying the same argument recursively proves minimality.
    """
    core, prefix = _peel(adj, range(len(adj)))
    if not core:
        return [], prefix

    @lru_cache(None)
    def search(live, budget):
        for v in sorted(live):
            neighbors = adj[v] & live
            cost = len(neighbors) - 3
            if cost > budget:
                continue
            rest, free = _peel(adj, live - {v})
            if rest:
                if cost == budget:
                    continue
                suffix = search(rest, budget - cost)
                if suffix is None:
                    continue
                seeds, order = suffix
            else:
                seeds, order = [], []
            paid = [tuple(sorted((v, w))) for w in sorted(neighbors)[:cost]]
            return paid + seeds, [v] + free + order
        return None

    # In a 5-regular core two seeds can open at most one star. Removing
    # that star still leaves every other vertex with at least four hinges.
    lower = 3 if all(len(adj[v] & core) == 5 for v in core) else 1
    # Each residual vertex has degree at most five by positive defect.
    for k in range(lower, 2 * len(core) + 1):
        answer = search(core, k)
        if answer is not None:
            seeds, order = answer
            return seeds, prefix + order
    raise ArithmeticError("Failed to produce a hinge marking")


def classify(faces):
    """Return minimum k, seed edges and a full peeling order in input labels.

    Raise ValueError for an invalid polyhedral sphere or nonpositive defect.
    Mark the returned seeds, then visit the vertices in order. At each step
    at most three incident hinges are unknown, and all of them become known.
    """
    labels, adj = _surface(faces)
    seeds, order = _minimum(adj)
    return {
        "k": len(seeds),
        "seeds": [[labels[v], labels[w]] for v, w in seeds],
        "order": [labels[v] for v in order],
    }
