"""All three-dimensional contractions preserving the five face words.

The input is a realizable angle-labelled map. No dihedrals or preferred
metric are needed. Zero edges may form a whole subcomplex.
"""
from collections import Counter, defaultdict
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "openings"))
from canon import key
from direct import direct_length_test


def edges(v):
    return [tuple(sorted((x, y))) for x, y in zip(v, v[1:] + v[:1])]


def kind(w):
    if len(w) == 3:
        return "T"
    if len(w) == 5:
        return "P"
    return "R" if w[0] == 4 else "A" if w[0] == w[2] else "Z"


def signature(faces):
    return "".join(sorted(kind(w) for v, w in faces))


def zero_sets(faces):
    """Enumerate supports. Equal status does not require equal length."""
    group = {e: e for v, w in faces for e in edges(v)}
    sums = []

    def together(edges):
        old = {group[e] for e in edges}
        group.update({e: min(old) for e, g in group.items() if g in old})

    for v, w in faces:
        side = edges(v)
        k = kind(w)
        if k in "TP":
            together(side)
        elif k in "RA":
            together(side[::2])
            together(side[1::2])
        else:
            i, = [i for i in range(4) if w[i] == w[(i+1) % 4] == 3]
            together([side[i-1], side[i-3]])
            sums.append((side[i], side[i-2], side[i-1]))

    # A long base is positive iff the short base or leg is positive.
    index = {e: i for i, e in enumerate(sorted(set(group.values())))}
    bits = {e: 1 << index[g] for e, g in group.items()}
    eq = sorted({tuple(bits[e] for e in row) for row in sums})
    full = (1 << len(index)) - 1

    def visit(zero, live):
        while True:
            before = zero, live
            for base, short, leg in eq:
                if zero & base:
                    zero |= short | leg
                if zero & short and zero & leg:
                    zero |= base
                if live & (short | leg):
                    live |= base
                if live & base:
                    if zero & short:
                        live |= leg
                    if zero & leg:
                        live |= short
            if live & zero:
                return
            if before == (zero, live):
                break
        free = full ^ (live | zero)
        if free:
            bit = free & -free
            yield from visit(zero | bit, live)
            yield from visit(zero, live | bit)
        elif zero and live:
            yield [e for e, b in bits.items() if zero & b]

    yield from visit(0, 0)


def quotient(faces, zero):
    """Identify endpoints, keep the area faces and check the quotient."""
    vertex = {x: x for v, _ in faces for x in v}
    for x, y in zero:
        a, b = vertex[x], vertex[y]
        if a != b:
            vertex.update({z: a for z, c in vertex.items() if c == b})
    n = len(set(vertex.values()))
    if n < 4:
        return
    parent, image, darts = [], set(), set()
    for v, w in faces:
        cycle = [vertex[x] for x in v]
        for e, pair in zip(edges(v), edges(cycle)):
            if (pair[0] == pair[1]) != (e in zero):
                return
            if pair[0] != pair[1]:
                image.add(pair)
        new = list(dict.fromkeys(cycle))
        if len(new) < 3:
            continue
        if len(new) < len(v):
            if kind(w) != "Z" or len(new) != 3:
                return
            w = [3, 3, 3]
        for j, x in enumerate(new):
            dart = (new[j-1], x)
            if dart in darts:
                return
            darts.add(dart)
        parent.append([new, w])

    if len(parent) < 4 or n - len(image) + len(parent) != 2:
        return
    if darts != {(x, y) for a, b in image for x, y in [(a, b), (b, a)]}:
        return
    if min(Counter(x for x, y in darts).values()) < 3:
        return
    turns = defaultdict(dict)
    for v, w in parent:
        for i, x in enumerate(v):
            turns[x][v[i-1]] = v[(i+1) % len(v)]
    for around in turns.values():
        first = next(iter(around))
        x = first
        for i in range(len(around)):
            x = around[x]
            if x == first and i+1 < len(around):
                return
        if x != first:
            return
    for i, (v, w) in enumerate(parent):
        for u, _ in parent[:i]:
            common = set(v).intersection(u)
            if len(common) > 2:
                return
            if len(common) == 2 and not set(edges(v)).intersection(edges(u)):
                return
    return parent


def reductions(faces):
    """One witness per distinct proper parent, up to reflection."""
    seen = set()
    for zero in zero_sets(faces):
        parent = quotient(faces, zero)
        if not parent:
            continue
        code = key(parent)
        if code in seen:
            continue
        seen.add(code)
        if direct_length_test(parent, {e for v, w in parent for e in edges(v)}):
            yield code, parent, zero
