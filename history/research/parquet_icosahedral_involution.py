"""Verify the involution on all fully cut icosahedral opening patterns.

Run with Python 3.10 or later. The standard library suffices. Use --register
to cross-check the optional Atlas JSON and --rotunda to compare the original
rotunda permutations and signed cuts. The only external indexing convention
is that 4,208,100 family-3 types precede the fully cut icosahedron.

Two further checks use the same action for the free bevels on a truncated
dodecahedron and its point stabilizer for the intact, unshifted rotundas.
The arithmetic acts on six projective lines marked by a directed graph,
considered up to orthogonal equivalence and global reversal of its arrows.
It does not act by conjugating the coordinates of an opened solid.
"""

import argparse
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations, product
import json
from math import prod
from pathlib import Path


V = tuple(range(6))
LINE = (1, 2, 3, 5, 4, 0)  # Atlas axes in order 0,1,2,3,4,infinity
LABELS = "0123456789AB"
OPPOSITE = "9AB678"
OFFSET = 4_208_100
# Each coefficient counts at most 2^30 masks per group element.
Q = 1 << 40

# Row i and column j identify the contact represented by i -> j in the
# table on page 2 of Midpoint cuts of the icosahedron. The diagonal is blank.
TABLE = (
    "-- 7B 13 28 5A 46",
    "24 -- 89 57 06 3B",
    "6A 05 -- 49 38 17",
    "5B 48 07 -- 12 9A",
    "18 39 56 AB -- 02",
    "37 26 4A 01 9B --",
)
ARC = {e: (i, j) for i, row in enumerate(TABLE)
       for j, e in enumerate(row.split()) if i != j}
EDGES = sorted(ARC)
FACES = ["".join(t) for t in combinations(LABELS, 3)
         if all(a + b in ARC for a, b in combinations(t, 2))]


def projective_action():
    """Derive the geometric group and the arithmetic permutation separately."""
    # Pairs encode a + b*phi, with phi^2 = 1 + phi.
    lines = []
    for s in (1, -1):
        v = ((0, 0), (1, 0), (0, s))
        lines.extend(v[i:] + v[:i] for i in range(3))

    # Multiply by phi after conjugating phi to 1-phi and switching y and z.
    # phi * conjugate(a + b*phi) = -b + a*phi.
    signed = {tuple((s*a, s*b) for a, b in v): (i, s)
              for i, v in enumerate(lines) for s in (1, -1)}
    tau = tuple(signed[tuple((-b, a) for a, b in (x, z, y))][0]
                for x, y, z in lines)
    assert tau == (3, 5, 4, 0, 2, 1)

    # Off-diagonal dot products are ±phi. Equality of signed Gram matrices
    # is exactly the condition for an axis permutation to lift to an isometry.
    dots = {}
    for i, j in permutations(V, 2):
        pairs = list(zip(lines[i], lines[j]))
        assert sum(a*c + b*d for (a, b), (c, d) in pairs) == 0
        dots[i, j] = sum(a*d + b*c + b*d for (a, b), (c, d) in pairs)
        assert abs(dots[i, j]) == 1
    vertex = {(i, 1): LABELS[i] for i in V} | {(i, -1): OPPOSITE[i] for i in V}
    assert sorted("".join(sorted((vertex[i, s], vertex[j, s*dots[i, j]])))
                  for i, j in combinations(V, 2) for s in (1, -1)) == EDGES

    geometric = set()
    for p in permutations(V):
        signs = [1] + [dots[0, i] * dots[p[0], p[i]] for i in V[1:]]
        if any(dots[i, j] != signs[i]*signs[j]*dots[p[i], p[j]]
               for i, j in combinations(V, 2)):
            continue
        for lift in (1, -1):
            move = {v: vertex[p[i], s*lift*signs[i]] for (i, s), v in vertex.items()}
            for reverse in (False, True):
                if all(ARC["".join(sorted(move[u] for u in e))] ==
                       ((p[j], p[i]) if reverse else (p[i], p[j]))
                       for e, (i, j) in ARC.items()):
                    geometric.add((p, reverse))

    # Points 0,1,2,3,4,infinity in P^1(F_5), written as Atlas axes.
    square, nonsquare = set(), set()
    for a, b, c, d in product(range(5), repeat=4):
        det = (a*d - b*c) % 5
        if not det:
            continue

        def image(x):
            n, m = (a, c) if x == 5 else (a*x + b, c*x + d)
            return 5 if m % 5 == 0 else n * pow(m, -1, 5) % 5

        p = tuple(LINE[image(LINE.index(i))] for i in V)
        (square if det in (1, 4) else nonsquare).add(p)

    assert len(square) == len(nonsquare) == 60 and square.isdisjoint(nonsquare)
    assert geometric == set(product(square, (False, True)))
    assert nonsquare == {tuple(tau[i] for i in p) for p in square}
    assert tuple(tau[i] for i in tau) == V
    return tau, square, nonsquare


def check_flow_model():
    """The displacement map has image equal to the circulation space."""
    # z_uv = a_u + a_v - b_f - b_g. Each column is a circulation.
    pivots = {}
    for cell in list(LABELS) + FACES:
        sites = [e for e in EDGES if set(e) <= set(cell) or set(cell) <= set(e)]
        assert Counter(ARC[e][0] for e in sites) == Counter(ARC[e][1] for e in sites)
        row = {e: Fraction(1) for e in sites}
        while row:
            i = min(row)
            if i not in pivots:
                pivots[i] = {e: x / row[i] for e, x in row.items()}
                break
            scale = row[i]
            for e, x in pivots[i].items():
                row[e] = row.get(e, 0) - scale*x
                if not row[e]:
                    del row[e]
    assert len(pivots) == 30 - 6 + 1


def cycles(objects, image):
    left = set(objects)
    while left:
        x = next(iter(left))
        orbit = []
        while x in left:
            left.remove(x)
            orbit.append(x)
            x = image(x)
        assert x == orbit[0]
        yield orbit


def partitions(n):
    """Block sizes of all set partitions, with multiplicity."""
    if n == 0:
        yield ()
        return
    for p in partitions(n - 1):
        yield p + (1,)
        for i in range(len(p)):
            yield p[:i] + (p[i] + 1,) + p[i+1:]


@cache
def dag(sizes):
    """Acyclic digraphs of components by inclusion-exclusion on sinks."""
    if not sizes:
        return 1
    total = 0
    for mask in range(1, 1 << len(sizes)):
        rest = tuple(s for i, s in enumerate(sizes) if not (mask >> i) & 1)
        places = sum(rest) * (sum(sizes) - sum(rest))
        total += (-1)**(mask.bit_count() + 1) * (1 + Q)**places * dag(rest)
    return total


@cache
def strong(n):
    return (1 + Q)**(n*(n - 1)) - sum(
        prod(strong(k) for k in p) * dag(p) for p in partitions(n) if len(p) > 1)


def arc_orbits(p, reverse):
    def image(e):
        i, j = e
        return (p[j], p[i]) if reverse else (p[i], p[j])
    return cycles(permutations(range(len(p)), 2), image)


def fixed(p, reverse):
    """Count invariant cyclic supports by degree, evaluated at Q."""
    vertices = tuple(range(len(p)))
    if p == vertices and not reverse:
        # A union of strong components with no edges between them.
        return sum(prod(strong(k) for k in part) for part in partitions(len(p)))

    arcs = tuple(permutations(vertices, 2))
    bit = {e: 1 << i for i, e in enumerate(arcs)}
    masks = [sum(bit[e] for e in orbit) for orbit in arc_orbits(p, reverse)]
    # A selected arc lies on a directed cycle iff it can return. Equivalently,
    # every cut meets the support in both directions or neither.
    cuts = []
    for s in range(1, 1 << (len(p) - 1)):
        out = sum(bit[i, j] for i, j in arcs if s >> i & 1 and not s >> j & 1)
        inc = sum(bit[j, i] for i, j in arcs if s >> i & 1 and not s >> j & 1)
        cuts.append((out, inc))
    counts = Counter()
    support = 0
    for k in range(1 << len(masks)):
        if k:
            support ^= masks[(k & -k).bit_length() - 1]
        if all(bool(support & a) == bool(support & b) for a, b in cuts):
            counts[support.bit_count()] += 1
    return sum(n * Q**k for k, n in counts.items())


def average(perms):
    """Ordinary Burnside average, or the fixed-orbit count in the other coset."""
    classes = {}
    for p in perms:
        shape = tuple(sorted(map(len, cycles(range(len(p)), p.__getitem__))))
        classes.setdefault(shape, []).append(p)
    total = 0
    for shape, group in sorted(classes.items()):
        # Conjugation by any permutation of the six axes preserves feasibility.
        a, b = (fixed(group[0], r) for r in (False, True))
        total += len(group) * (a + b)
        print(f"{len(group):2} x {str(shape):19} {a % (Q-1):12,} {b % (Q-1):12,}")
    value, rem = divmod(total, 2 * len(perms))
    assert rem == 0
    return [value // Q**i % Q for i in range(31)]


def bevel_count(perms):
    """With no seats or collapses, a bevel mask is any subset of the arcs."""
    total = sum(2**len(list(arc_orbits(p, r))) for p in perms for r in (False, True))
    count, rem = divmod(total, 2 * len(perms))
    assert rem == 0
    return count


def point_stabilizer(perms):
    """Mark the isolated axis infinity and remove it, retaining the mark."""
    return {tuple(LINE.index(p[i]) for i in LINE[:5]) for p in perms if p[LINE[5]] == LINE[5]}


def contact_arcs(staggered):
    """Spokes followed by rim edges on each cap. Lower arrows are reversed."""
    arcs = []
    for b, rim, i in product(range(2), range(2), range(5)):
        j = i - 2*b*staggered
        u, v = (j - 2, j) if rim else (j - 1, j - 2)
        arcs.append((v % 5, u % 5) if b else (u % 5, v % 5))
    assert set(arcs) == set(permutations(range(5), 2))
    return arcs


def rotunda_actions(staggered):
    """Check the contact actions for both alignments against the axis action."""
    arcs = contact_arcs(staggered)
    for a, d, swap in product(range(5), (1, -1), (0, 1)):
        # A reflection sends the edge {i,i+1} to an edge beginning one
        # position earlier than the image of i. A stagger adds half a step.
        contacts = []
        for b, rim, i in product(range(2), range(2), range(5)):
            c = b ^ swap
            offset = (swap + d*b - c)//2 if staggered else 0
            j = (a + d*i + offset - rim*(d == -1)) % 5
            contacts.append(10*c + 5*rim + j)
        # Reflection and cap exchange each reverse all arrows.
        p = tuple((a + d*x - 3*(d == -1) - 2*swap*staggered) % 5 for x in range(5))
        reverse = (d == -1) ^ bool(swap)
        assert [arcs[k] for k in contacts] == [
            (p[j], p[i]) if reverse else (p[i], p[j]) for i, j in arcs]
        yield tuple(contacts), (p, reverse)


def related_families(group, coset):
    n, f = map(bevel_count, (group, coset))
    assert (n, f) == (8_972_888, 24_784)
    print(f"Free bevels: {n:,} types · {f:,} fixed · {(n-f)//2:,} exchanged pairs")

    small, other = map(point_stabilizer, (group, coset))
    assert small == {tuple((a + d*x) % 5 for x in range(5))
                     for a, d in product(range(5), (1, -1))}
    assert other == {tuple(2*x % 5 for x in p) for p in small}
    for staggered in (False, True):
        assert {g for _, g in rotunda_actions(staggered)} == set(product(small, (False, True)))
    print("Marked isolated axis, geometric group then nonsquare coset")
    n, f = (sum(average(part)) for part in (small, other))
    assert (n, f) == (29_626, 18)
    print(f"Intact unshifted rotundas: {n:,} types · {f:,} fixed · {(n-f)//2:,} exchanged pairs")


def compare_rotundas():
    """Optional comparison with the original actions and projected equations."""
    from parquet_rotunda_burnside import CUTS, LABELS as letters, group

    cuts = json.loads(CUTS.read_text())
    for kind in ("seam", "rectangles0", "rectangles1", "trapezoids1"):
        staggered = kind.endswith("1")
        arcs = contact_arcs(staggered)
        assert [g[:20] for g in group(kind)] == [p for p, _ in rotunda_actions(staggered)]
        key = ("00000" if kind == "seam" else kind) + "/00"
        pairs = set()
        for s in range(1, 16):
            out = "".join(letters[k] for k, (i, j) in enumerate(arcs)
                          if s >> i & 1 and not s >> j & 1)
            inc = "".join(letters[k] for k, (i, j) in enumerate(arcs)
                          if s >> j & 1 and not s >> i & 1)
            pairs.add(tuple(sorted((out, inc))))
        # Digits refer to optional shifts, which are absent in this comparison.
        assert pairs == {tuple(sorted("".join(x for x in side if x.isalpha())
                                      for side in pair)) for pair in cuts[key]}
        print(f"{kind}: all 20 contact actions and 15 signed cuts match.")


def examples(tau, group, counts):
    # The only three-arc supports are directed triangles. The Atlas orders
    # orbits by their minimum numerical edge masks within each opening count.
    def mask(i, j, k):
        tri = {(i, j), (j, k), (k, i)}
        return sum(1 << t for t, e in enumerate(EDGES) if ARC[e] in tri)

    def canonical(tri):
        return min(mask(*(p[i] for i in orient))
                   for p in group for orient in (tri, tri[::-1]))

    first = OFFSET + 1 + sum(counts[:3])
    masks = sorted({canonical(t) for t in permutations(V, 3)})
    assert len(masks) == counts[3] == 2
    for t in permutations(V, 3):
        assert canonical(t) != canonical(tuple(tau[i] for i in t))
    for n, m in enumerate(masks, first):
        selected = [e for k, e in enumerate(EDGES) if m >> k & 1]
        faces = Counter(3 + sum(set(e) <= set(f) for e in selected) for f in FACES)
        print(f"Type {n:,}  {selected}  remnant sides {dict(sorted(faces.items()))}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--register", type=Path, help="optional Atlas midpoint-cut JSON")
    parser.add_argument("--rotunda", action="store_true", help="compare rotunda actions and cuts")
    args = parser.parse_args()
    check_flow_model()
    tau, group, coset = projective_action()
    print("Axis permutation", tau)
    print("Geometric group           ordinary     reversed")
    counts = average(group)
    print("Nonsquare coset           ordinary     reversed")
    fixed_counts = average(coset)
    assert all(0 <= f <= n and (n - f) % 2 == 0 for n, f in zip(counts, fixed_counts))
    n, f = sum(counts), sum(fixed_counts)
    print(f"{n:,} types · {f:,} fixed · {(n-f)//2:,} exchanged pairs")
    assert (n, f) == (6_170_724, 19_250)
    examples(tau, group, counts)
    related_families(group, coset)
    if args.rotunda:
        compare_rotundas()
    if args.register:
        data = json.loads(args.register.read_text())
        full, = (c for c in data["cores"] if len(c["cut"]) == 12)
        assert data["edges"] == EDGES and data["faces"] == FACES
        assert full["arcs"] == {e: list(a) for e, a in ARC.items()}
        assert full["types"] == n and full["by_openings"] == counts
        assert sum(c["types"] for c in data["cores"] if c is not full) == OFFSET
        print("Verified the Atlas arc table, numbering offset and all 31 orbit counts.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run this verifier with assertions enabled.")
    main()
