#!/usr/bin/env python3
"""Burnside count of decorated dodecahedra with a B, using only the icosahedron.

Run with Python >=3.10. No catalogue, package or data input. Record fixed
counts for each symmetry and orbit totals by number of seats and centers.
"""
from collections import Counter
from functools import cache, lru_cache
from itertools import combinations
import json
from pathlib import Path

DEST = Path(__file__).resolve().parents[3] / 'output/b-universal/decorated'


def union(masks):
    value = 0
    for mask in masks:
        value |= mask
    return value


def icosahedron():
    # Two pentagonal rings and two poles, labelled to sweep the rings in order.
    edges = set()
    for i in range(5):
        a, b = 2*i+1, 2*i+2
        c, d = 2*((i+1) % 5)+1, 2*((i+1) % 5)+2
        edges.update([(0, a), (b, 11), (a, c), (b, d), (a, b), (b, c)])
    return sorted(tuple(sorted(edge)) for edge in edges)


V = range(12)
E = icosahedron()
INC = [sum(1 << i for i, e in enumerate(E) if v in e) for v in V]
N = [sum(1 << w for w in V if INC[v] & INC[w]) for v in V]  # closed
F = []
for f in combinations(V, 3):
    edges = sum(1 << i for i, (a, b) in enumerate(E) if a in f and b in f)
    if edges.bit_count() == 3:
        F.append((sum(1 << v for v in f), edges))
assert len(E) == 30 and len(F) == 20 and all(m.bit_count() == 6 for m in N)
assert all(sum(bool(t & (1 << e)) for _, t in F) == 2 for e in range(30))


def automorphisms(g=()):
    """Extend all partial bijections preserving adjacency and nonadjacency."""
    v = len(g)
    if v == 12:
        yield g
        return
    for w in V:
        if w not in g and all(bool(INC[v] & INC[i]) == bool(INC[w] & INC[j])
                              for i, j in enumerate(g)):
            yield from automorphisms(g + (w,))


def cycles(p):
    seen = 0
    for i in range(len(p)):
        if seen & (1 << i):
            continue
        cycle = 0
        while not (cycle & (1 << i)):
            cycle |= 1 << i
            i = p[i]
        seen |= cycle
        yield cycle


def fixed(g):
    # Every invariant panel subset together with its number of cycles.
    subsets = [(0, 0)]
    for c in cycles(g):
        subsets += [(s | c, k+1) for s, k in subsets]
    independent = []
    for s, k in subsets:
        if all((N[v] & s).bit_count() == 1 for v in V if s & (1 << v)):
            hood = union(N[v] for v in V if s & (1 << v))
            independent.append((s, k, hood))

    action = [E.index(tuple(sorted((g[a], g[b])))) for a, b in E]
    orbits = list(cycles(action))
    edge_orbit = {1 << i: c for i in range(30) for c in orbits if c & (1 << i)}

    @cache
    def step(remaining):
        cycle = edge_orbit[remaining & -remaining]
        assert remaining & cycle == cycle
        rest = remaining ^ cycle
        closing = [t for _, t in F if t & cycle and not t & rest]
        frontier = union(t for _, t in F if t & rest)
        return cycle, rest, closing, frontier

    @lru_cache(maxsize=200000)
    def avoid_t(remaining, chosen=0):
        """Count orbit unions with no triangle containing exactly two chosen edges.

        Only free edges are recorded. At a triangle meeting a collapsed panel
        or seat at most one edge is free, and a T22 is impossible there.
        """
        if not remaining:
            return 1
        cycle, rest, closing, frontier = step(remaining)
        return sum(avoid_t(rest, s & frontier) for s in (chosen, chosen | cycle)
                   if all((s & t).bit_count() != 2 for t in closing))

    def unrestricted(mask):
        return 1 << sum(bool(c & mask) for c in orbits)

    counts = Counter()
    for D, _ in subsets:
        centers = [(m.bit_count(), 3**k) for m, k, hood in independent if not hood & ~D]
        # If one panel is collapsed, its two incident bevels are forced.
        # A Q25 then occurs exactly when the opposite edge is beveled too.
        q_triangles = union(t for f, t in F if (f & D).bit_count() == 1)
        for U, u, hood in independent:
            if D & hood:
                continue
            free = sum(1 << i for i, (a, b) in enumerate(E)
                       if not ((1 << a) | (1 << b)) & (D | U))
            safe = free & ~q_triangles
            total, no_q = unrestricted(free), unrestricted(safe)
            no_t, neither = avoid_t(free), avoid_t(safe)
            partition = (neither, no_q-neither, no_t-neither, total-no_t-no_q+neither)
            assert min(partition) >= 0 and sum(partition) == total
            for m, phases in centers:
                for kind, n in zip(KINDS, partition):
                    if n:
                        counts[m, U.bit_count(), kind] += n * (1 << u) * phases
    step.cache_clear()
    avoid_t.cache_clear()
    return counts


KINDS = ('neither', 'T22_only', 'Q25_only', 'both')


def row(counter):
    return {k: counter[k] for k in KINDS} | {'with_B': sum(counter[k] for k in KINDS[1:])}


def main():
    totals = Counter()
    terms = []
    for g in automorphisms():
        counts = fixed(g)
        totals.update(counts)
        per_kind = Counter()
        for (_, _, kind), n in counts.items():
            per_kind[kind] += n
        terms.append(dict(permutation=g, **row(per_kind)))
    order = len(terms)
    assert order == 120 and all(n % order == 0 for n in totals.values())
    table, summary = [], Counter()
    for m, u in sorted({(m, u) for m, u, _ in totals}):
        counts = Counter({kind: totals[m, u, kind] // order for kind in KINDS})
        table.append(dict(centers=m, seats=u, **row(counts)))
        summary.update(counts)
    result = dict(scope='All truncated decorations. The untruncated dodecahedron has no B.',
                  orbits=row(summary), by_centers_and_seats=table, fixed_counts=terms)
    DEST.mkdir(parents=True, exist_ok=True)
    (DEST / 'burnside.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: v for k, v in result.items() if k != 'fixed_counts'}, indent=2))


if __name__ == '__main__':
    main()
