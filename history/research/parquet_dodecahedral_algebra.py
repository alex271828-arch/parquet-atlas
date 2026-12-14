"""Burnside, the graded algebra and the maximal Hibi pieces for decorated dodecahedra.

Run with Python 3.10+ and no packages. Build the icosahedron over F_5.
No atlas, group library, precomputed orbit list or geometric data are inputs.
"""
from collections import Counter
from itertools import combinations, product


def sign_class(a, b):
    return min((a % 5, b % 5), (-a % 5, -b % 5))


def det(v, w):
    (a, b), (c, d) = v, w
    return (a * d - b * c) % 5


V = sorted({sign_class(x, y) for x, y in product(range(5), repeat=2)} - {(0, 0)})
N = len(V)
ALL = (1 << N) - 1
BITS = [1 << i for i in range(N)]
EDGE = [BITS[i] | BITS[j] for i, j in combinations(range(N), 2)
        if det(V[i], V[j]) in (1, 4)]
HOOD = [sum(b for b in BITS if b == a or a | b in EDGE) for a in BITS]
AXIS = [min(i, V.index(sign_class(2*x, 2*y))) for i, (x, y) in enumerate(V)]


def group():
    matrices = {}
    for a, b, c, d in product(range(5), repeat=4):
        delta = (a*d - b*c) % 5
        if delta in (1, 4):
            g = tuple(V.index(sign_class(a*x + b*y, c*x + d*y)) for x, y in V)
            matrices[g] = delta
    assert N == 12 and len(EDGE) == 30 and len(set(AXIS)) == 6
    assert len(matrices) == 120
    assert all({image(g, e) for e in EDGE} == set(EDGE) for g in matrices)
    return matrices


def image(g, mask):
    return sum(BITS[g[i]] for i in range(N) if BITS[i] & mask)


def cycles(g, masks):
    """Return pairs (union of supports, orbit length)."""
    left = set(masks)
    out = []
    while left:
        x = next(iter(left))
        support = length = 0
        while x in left:
            left.remove(x)
            support |= x
            length += 1
            x = image(g, x)
        out.append((support, length))
    return out


def union(items):
    ans = 0
    for item in items:
        ans |= item
    return ans


def hood(mask):
    return union(h for b, h in zip(BITS, HOOD) if b & mask)


def independent(mask):
    return not any(mask & e == e for e in EDGE)


def axes(mask):
    return union(BITS[a] for a, b in zip(AXIS, BITS) if mask & b)


def marked_fans(g):
    """A second count using the fivefold facets of the uncapped H3 fan.

    W records actual decagons, including diminished centers. C records
    all raised caps, without distinguishing the route to the decagon.
    """
    vc, ec = cycles(g, BITS), cycles(g, EDGE)
    invariant = [0]
    for orbit, _ in vc:
        invariant += [s | orbit for s in invariant]
    marks = [(s, sum(bool(s & orbit) for orbit, _ in vc), axes(s).bit_count())
             for s in invariant if independent(s)]
    result = Counter({0: 1})  # The separate all-point case at the triangle rays.
    for W in invariant:
        isolated = union(b for b, h in zip(BITS, HOOD) if h & W == b)
        interior = union(b for b, h in zip(BITS, HOOD) if h & W == h)
        for C, cap_orbits, axis_count in marks:
            if C & ~(isolated | interior):
                continue
            # Isolated decagons can have all five betas positive or all
            # zero. A mark forces zero. Internal edges away from marks vary.
            free_sites = sum(bool(o & isolated & ~C) for o, _ in vc)
            free_edges = sum(s & (W & ~C) == s for s, _ in ec)
            result[axis_count] += 2**(cap_orbits + free_sites + free_edges)
    return result


def fixed(g):
    """Simultaneously count ideals, free bevels, maximal events and new axes."""
    vc, ec = cycles(g, BITS), cycles(g, EDGE)
    masks = [(0, ())]
    for cycle, _ in vc:
        masks += [(s | cycle, parts + (cycle,)) for s, parts in masks]
    sites = [(s, parts, hood(s)) for s, parts in masks if independent(s)]
    # The empty ideal is the founder. For all other ideals tau is present.
    bins = Counter()
    axis_counts = Counter({0: 1})
    graded = Counter({0: 1})
    for D, _ in masks:
        centers = [(m, p, h) for m, p, h in sites if h & D == h]
        for U, seats, blocked in sites:
            if D & blocked:
                continue
            cycle_sizes = [r for support, r in ec if not support & (D | U)]
            bits = 2 ** (len(cycle_sizes) + len(seats))
            # Each free edge orbit is off or contributes all its elements.
            poly = [1]
            for r in cycle_sizes:
                poly += [0]*r
                for j in range(len(poly)-1, r-1, -1):
                    poly[j] += poly[j-r]
            for M, parts, covered in centers:
                bins[M.bit_count(), U.bit_count()] += bits * 3**len(parts)
                # Phase zero is flat. The other two phases add a five-line set.
                for colors in product(range(3), repeat=len(parts)):
                    extra = union(p for p, color in zip(parts, colors) if color)
                    axis_counts[axes(U | extra).bit_count()] += bits
                shift = U.bit_count() + M.bit_count() + (D & ~covered).bit_count()
                for b, coeff in enumerate(poly):
                    degree = shift + b
                    # When there are no other events, tau alone is maximal.
                    graded[degree or 1] += coeff * 2**len(seats) * 3**len(parts)
    assert sum(bins.values()) + 1 == sum(axis_counts.values()) == sum(graded.values())
    return bins, axis_counts, graded


def maximal_ideals(G):
    """Count colored maximal ideals, classifying pair distances as well."""
    totals, orbits = Counter(), {}
    sites = [s for s in range(ALL+1) if independent(s)]
    for U in sites:
        D = ALL ^ hood(U)
        available = ALL ^ hood(hood(U))
        for M in sites:
            if M & ~available or available & ~hood(M):
                continue
            dim = (1 + sum(not e & U for e in EDGE) + D.bit_count()
                   + U.bit_count() + M.bit_count())
            u, m = U.bit_count(), M.bit_count()
            kind = (u, m, dim)
            totals[kind] += 2**u * 3**m
            # Zero is unmarked; ordinary colors 1,2; modified colors 3,4,5.
            options = [range(1, 3) if b & U else range(3, 6) if b & M else (0,)
                       for b in BITS]
            for colors in product(*options):
                rep = min(tuple(colors[i] for i in g) for g in G)
                assert orbits.setdefault(rep, kind) == kind
    print('U M dimension : labeled components, component orbits')
    counts = Counter(orbits.values())
    for key in sorted(totals, key=lambda item: -item[-1]):
        print(*key, ':', totals[key], counts[key])
    assert sum(totals.values()) == 970 and len(orbits) == 32


def main():
    G = group()
    combined = [Counter() for _ in range(3)]
    classes = Counter()
    for g, delta in G.items():
        data = fixed(g)
        assert marked_fans(g) == data[1], (g, data[1])
        for c, row in zip(combined, data):
            c.update(row)
        classes[delta, sum(data[1].values())] += 1
    for c in combined:
        for key in c:
            assert c[key] % len(G) == 0
            c[key] //= len(G)
    bins, axes_count, graded = combined
    print('Both counts agree for every symmetry and number of raised-cap axes.')
    print('Fixed counts incl. founder (det mod 5, fixed) -> multiplicity')
    print(dict(sorted(classes.items())))
    print('Non-founder counts (M,U):', dict(sorted(bins.items())))
    print('Number of edge lines -> types:', {15+5*k: axes_count[k] for k in sorted(axes_count)})
    print('Invariant graded dimensions:', [graded[i] for i in range(max(graded)+1)])
    oriented = sum(count * n for (delta, count), n in classes.items() if delta == 1) // 60
    print('Oriented:', oriented, 'Unoriented:', sum(graded.values()))
    assert sum(bins.values())+1 == sum(graded.values()) == sum(axes_count.values()) == 22965305
    assert oriented == 45805009 and axes_count[0] == 13409031
    assert graded[0] == 1 and graded[1] == 8 and max(graded) == 30 and graded[30] == 1
    maximal_ideals(G)


if __name__ == '__main__':
    main()
