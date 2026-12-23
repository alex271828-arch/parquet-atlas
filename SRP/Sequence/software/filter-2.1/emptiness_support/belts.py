"""Coupled signed hinge phases around every polygonal belt of a closed map."""

from collections import defaultdict, deque
from functools import lru_cache
from .phase import transitions
from .unsigned import StarNetwork


def map_stars(faces):
    """Return the cyclic neighbors and sector sizes from coherent face cycles."""
    arcs = defaultdict(dict)
    for face in faces:
        for i, v in enumerate(face):
            prev, nxt = face[i-1], face[(i+1) % len(face)]
            if prev in arcs[v]:
                raise ValueError("inconsistent face orientation")
            arcs[v][prev] = nxt, len(face)
    stars = {}
    for v, arc in arcs.items():
        root = current = min(arc)
        neighbors, sizes = [], []
        while current not in neighbors:
            if current not in arc:
                raise ValueError("open vertex link")
            neighbors.append(current)
            current, size = arc[current]
            sizes.append(size)
        if current != root or len(neighbors) != len(arc) or not 3 <= len(arc) <= 5:
            raise ValueError("unsupported vertex link")
        stars[v] = neighbors, sizes
    return stars


def constraints(faces, stars):
    edge_ids, belts = {}, []
    for face in faces:
        variables, words = [], []
        for i, v in enumerate(face):
            prev = face[i-1]
            edge = tuple(sorted((v, prev)))
            variables.append(edge_ids.setdefault(edge, len(edge_ids)))
            rays, sizes = stars[v]
            j = rays.index(prev)
            # The direct prev -> next sector is the base face. Traverse the
            # other sectors backwards to meet the outgoing edge last.
            if sizes[j] != len(face) or rays[(j+1) % len(rays)] != face[(i+1) % len(face)]:
                raise ValueError("invalid face sector")
            words.append((len(face), *(sizes[(j-k) % len(rays)] for k in range(1, len(rays)))))
        belts.append((tuple(variables), tuple(words)))
    return list(edge_ids), belts


@lru_cache(maxsize=65536)
def advance(word, m, mask):
    table = transitions(word, m)
    out = 0
    while mask:
        digit = mask & -mask
        out |= table[digit.bit_length()-1]
        mask ^= digit
    return out


@lru_cache(maxsize=32768)
def supported(words, m, domains):
    """Union every closed walk on a cycle of per-corner transition relations."""
    n = len(words)
    order = min(range(n), key=lambda j: domains[j].bit_count())
    kept = [0]*n
    seeds = domains[order]
    while seeds:
        bit = seeds & -seeds
        seeds ^= bit
        visits = [bit]
        for j in range(n):
            i = (order+j) % n
            reachable = advance(words[i], m, visits[-1]) & domains[(i+1) % n]
            if not reachable:
                break
            visits.append(reachable)
        if len(visits) != n+1 or not visits[-1] & bit:
            continue
        back = bit
        for j in reversed(range(n)):
            i = (order+j) % n
            mask, pred = visits[j], 0
            rows = transitions(words[i], m)
            while mask:
                candidate = mask & -mask
                if rows[candidate.bit_length()-1] & back:
                    pred |= candidate
                mask ^= candidate
            back = pred
            kept[i] |= pred
    return tuple(kept)


def check(faces, stars, quadrant_bins=6, node_limit=16):
    edges, belts = constraints(faces, stars)
    incident = [[] for edge in edges]
    for fi, (variables, words) in enumerate(belts):
        for e in variables:
            incident[e].append(fi)
    network = StarNetwork(stars, edges, belts, quadrant_bins)
    full = (1 << (4*quadrant_bins))-1
    nodes = 0
    trace = []

    def review(domains, queue):
        queued = set(queue)
        while queue:
            fi = queue.popleft()
            queued.remove(fi)
            variables, words = belts[fi]
            surviving = supported(words, quadrant_bins, tuple(domains[e] for e in variables))
            if not all(surviving):
                trace.append(dict(face=fi, domains=[domains[e] for e in variables]))
                return True
            for e, mask in zip(variables, surviving):
                if mask == domains[e]:
                    continue
                domains[e] = mask
                for other in incident[e]:
                    if other != fi and other not in queued:
                        queue.append(other)
                        queued.add(other)
        return False

    def search(domains, dots, active):
        nonlocal nodes
        if nodes >= node_limit:
            return False
        nodes += 1
        while True:
            if review(domains, deque(active)):
                return True
            before = dots.copy()
            changes = network.narrow(domains, dots)
            if not all(dots) or not all(domains):
                trace.append(dict(unsigned_empty=[i for i,d in enumerate(dots) if not d],
                                  signed_empty=[edges[i] for i,d in enumerate(domains) if not d]))
                return True
            if not changes and dots == before:
                break
            active = sorted({fi for e in changes for fi in incident[e]})
        split = [(mask.bit_count(), e) for e, mask in enumerate(domains) if mask.bit_count() > 1]
        if not split:
            return False
        _, e = min(split)
        mask = domains[e]
        # A dyadic split of the finite domain covers both positive and negative
        # folds, including bins on quadrant and reflection boundaries.
        first = mask
        for _ in range(mask.bit_count()//2):
            first &= first-1
        trace.append(dict(edge=edges[e], domain=mask, first=first))
        for half in (first, mask ^ first):
            branch = domains.copy()
            branch[e] = half
            if not search(branch, dots.copy(), incident[e]):
                return False
        return True

    excluded = search([full]*len(edges), network.domains.copy(), range(len(belts)))
    return dict(excluded=excluded, reason="no_shared_signed_belt_phases" if excluded else "open_fold_domains",
                quadrant_bins=quadrant_bins, unsigned_bins=32, nodes=nodes, node_limit=node_limit,
                **({"trace": trace} if excluded else {}))
