"""Choose a triangular start and check the propagation order on a 5-regular sphere."""

from itertools import permutations
from geometry import _automorphisms
from hinge_jacobian import corners, edge


def propagation(links, seeds):
    known = set(seeds)
    ranks = {e: 0 for e in seeds}
    remaining = set(range(len(links)))
    stars = [{edge(v, w) for w in link} for v, link in enumerate(links)]
    order = []
    while remaining:
        ready = sorted(v for v in remaining if len(stars[v] - known) <= 3)
        if not ready:
            raise ValueError("Triangle did not span the map")
        for v in ready:
            remaining.remove(v)
            for e in stars[v] - known:
                ranks[e] = len(order) + 1
            known.update(stars[v])
        order.append(ready)
    return ranks, order


def prepare(faces, limit, single=None):
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    if any(len(f) not in (3, 4, 5) for f in faces) or 1 + max(map(max, faces)) > 63:
        raise ValueError("Expected at most 63 vertices and triangles, squares or pentagons")
    links = corners(faces, trivalent=single is not None)
    if single is None and not all(len(t) == 5 for t in links):
        raise ValueError("Swift Three requires degree five at every vertex")
    edges = sorted({edge(v, w) for v, r in enumerate(links) for w in r})
    index = {e: i for i, e in enumerate(edges)}
    actions = [p for _, p in _automorphisms(faces, len(links))]
    orbits = {(u, v): sorted({edge(p[u], p[v]) for p in actions}) for u, v in edges}
    # Keep many images of the first hinge. Among such triangles prefer
    # vertices of squares, then pentagons, then all-triangle stars.
    priority = {3: 0, 4: 2, 5: 1}
    weights = [priority[max(q[1] for q in link.values())] for link in links]

    def score(uvw):
        u, v, w = uvw
        return (
            -len(orbits[edge(u, v)]),
            -sum(weights[i] for i in uvw),
            -weights[u],
            -weights[v],
            uvw,
        )

    if single is None:
        tri = min((t for face in faces if len(face) == 3 for t in permutations(face)), key=score)
        u, v, w = tri
        seeds = (edge(u, v), edge(u, w), edge(v, w))
    else:
        tri = None
        seeds = (edge(*single),)
    rank, layers = propagation(links, seeds)
    orbit = orbits[seeds[0]]
    plan = dict(
        triangle=tri,
        seeds=seeds,
        propagation=layers,
        automorphisms=len(actions),
        first_edge_orbit=orbit,
        first_fold_nonnegative=True,
        edge_orbits=len({orbit[0] for orbit in orbits.values()}),
    )
    data = [
        len(links),
        len(edges),
        limit,
        *(index[e] for e in seeds),
        len(orbit),
        *(index[e] for e in orbit),
    ]
    for a, b in edges:
        data.extend((a, b, rank[a, b]))
    for v, link in enumerate(links):
        a = min(link)
        ids = []
        sectors = ""
        for _ in link:
            ids.append(index[edge(v, a)])
            a, n = link[a]
            sectors += str(n)
        i = min(range(len(link)), key=lambda i: sectors[i:] + sectors[:i])
        data.append(sectors[i:] + sectors[:i])
        data.extend(ids[i:] + ids[:i])
    data.extend(index[orbits[e][0]] for e in edges)
    return " ".join(map(str, data)) + "\n", edges, plan
