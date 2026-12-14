"""Count paired rotundas with no restored lateral panels, and antiprism joins.

Run with Python 3.10 or later. No files, census counts or packages are needed.
For intact poles we enumerate faces of the Birkhoff polytope containing I.
For two restored poles we use ten equally spaced directions in the plane.
"""

from itertools import product
from math import prod


V = range(5)
ARCS = tuple((i, j) for i in V for j in V if i != j)
DIAGONALS = tuple(((i, (i + 2) % 5), ((i + 2) % 5, i)) for i in V)
DIAMETERS = tuple((i, i+5) for i in V)

# Common rotation, reflection and cap exchange, in that order.
CLASSES = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (0, 1, 1))
MULTIPLICITIES = (1, 4, 5, 1, 4, 5)


def graph_cuts(arcs):
    """One incoming/outgoing test per cut, fixing 0 on the first side."""
    for sides in product((0, 1), repeat=4):
        if any(sides):
            side = (0,) + sides
            yield ([e for e in arcs if side[e[0]] < side[e[1]]],
                   [e for e in arcs if side[e[0]] > side[e[1]]])


def planar_cuts(rays):
    """The five diameters of the decagon give the signed half-plane tests."""
    for i in V:
        yield ([j for j in rays if 0 < (j - i) % 10 < 5],
               [j for j in rays if 5 < (j - i) % 10 < 10])


def fixed(symbols, cuts, pairs, image):
    """Return counts without shifts and with all optional shifts.

    A fixed support is a union of symbol orbits. A shift duplicates a
    direction already present in this support. On each orbit of pairs choose
    no shift, or choose one present direction and independently keep or omit
    its contact. A return exchanging the two directions forbids a shift.
    """
    bit = {x: 1 << i for i, x in enumerate(symbols)}
    tests = [(sum(bit[x] for x in p), sum(bit[x] for x in n)) for p, n in cuts]
    orbit = {}
    for x in symbols:
        if x in orbit:
            continue
        cycle = [x]
        while (y := image(cycle[-1])) != x:
            cycle.append(y)
        mask = sum(bit[y] for y in cycle)
        orbit.update((y, mask) for y in cycle)

    weights = {}
    for a, b in pairs:
        if orbit[a] != orbit[b]:
            weights[orbit[a] | orbit[b]] = bit[a] | bit[b]

    # Gray-code order toggles one complete orbit per step.
    cycles = list(dict.fromkeys(orbit.values()))
    support = plain = shifted = 0
    for k in range(1 << len(cycles)):
        if k:
            support ^= cycles[(k & -k).bit_length() - 1]
        if all(bool(support & p) == bool(support & n) for p, n in tests):
            plain += 1
            shifted += prod(1 + 2 * (support & pair).bit_count() for pair in weights.values())
    return plain, shifted


def seam_counts(rotation, reflection, exchange):
    # The reflection reverses both the cyclic order and every arc.
    # Cap exchange transposes the matrix, or negates the planar vectors.
    sign = -1 if reflection else 1

    def arc_image(e):
        i, j = ((rotation + sign * v) % 5 for v in e)
        return (j, i) if reflection ^ exchange else (i, j)

    def ray_image(j):
        return (2 * rotation + sign * j + 5 * exchange) % 10

    intact = fixed(ARCS, graph_cuts(ARCS), DIAGONALS, arc_image)
    both = fixed(range(10), planar_cuts(range(10)), DIAMETERS, ray_image)
    # One pole restored leaves three independent 5-cycles of contacts
    # and one of seam positions. The two pole choices cannot be exchanged.
    c = 1 if rotation else 3 if reflection else 5
    one = 0 if exchange else 2 * 2**(3 * c)
    return intact, (one, one * 3**c), both


def antiprism():
    """The caps are independent. Each cap has a tournament or a pentagon."""
    tournament = tuple((i, (i + d) % 5) for i in V for d in (-1, 2))
    rays = range(0, 10, 2)
    counts = []
    for r in (0, 1):
        intact, _ = fixed(tournament, graph_cuts(tournament), (),
                          lambda e: tuple((x + r) % 5 for x in e))
        restored, _ = fixed(rays, planar_cuts(rays), (), lambda j: (j + 2 * r) % 10)
        counts.append(intact + restored)
        print(f"One cap, rotation {r}: {intact} + {restored} = {counts[-1]}")
    # Each of five cap-exchanging reflections fixes one pair per first cap.
    n, m = counts
    total, rem = divmod(n*n + 4*m*m + 5*n, 10)
    assert rem == 0
    print(f"Antiprism orbits: {total:,}")


def main():
    rows = [seam_counts(*g) for g in CLASSES]
    print(f"{'Poles':>10} {'id':>12}" +
          "".join(f"{s:>11}" for s in ("rho", "sigma", "tau", "tau*rho", "tau*sigma")) +
          f"{'orbits':>13}")
    for mode, title in enumerate(("No shifts", "All shift choices")):
        print(title)
        for p in (0, 1, 2, None):
            values = [row[p][mode] if p is not None else sum(t[mode] for t in row)
                      for row in rows]
            total, rem = divmod(sum(n * v for n, v in zip(MULTIPLICITIES, values)), 20)
            assert rem == 0
            label = "all" if p is None else str(p)
            print(f"{label:>10} {values[0]:12,}" + "".join(f"{v:11,}" for v in values[1:])
                  + f"{total:13,}")
    antiprism()


if __name__ == "__main__":
    main()
