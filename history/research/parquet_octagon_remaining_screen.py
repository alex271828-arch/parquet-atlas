"""Upper bounds for first-layer assignments on the (3,3), (3,4), (4,4) belts.

Each closed x interval gives a graph of possible transitions from one marked
corner face to the next. A transition chooses a triangle or a trapezoid over
the intervening seed edge. Allow inconclusive interval tests and retain
full rooted words throughout. A genuine layer supplies a cycle in the graph
of every box containing its fold. The converse requires joint feasibility
at one x, shared lengths and rim compatibility.
"""
import json
from functools import cache
from itertools import combinations_with_replacement
from math import prod

from flint import arb, ctx

from parquet_hp_window import quad_domain
from parquet_layer_belts import _corner_words, _edge_words
from parquet_layer_links import interval_outer_link
from parquet_mixed_chains import REAL
from parquet_octagon_55_windows import retained, spoke_cosines
from parquet_octagon_layers import orbit, stabilizer

CASES = tuple(combinations_with_replacement((3, 4), 2))
TWELVE = (12, 3)
WORDS = {m: tuple(w for w in _corner_words(m) if retained(w)) for m in (3, 4)}
PANELS = ((3, 3, 3), (3, 3, 6, 6))


def sites(a, b):
    return ((6, a), (6, a), TWELVE, TWELVE, (6, b), (6, b), TWELVE, TWELVE)


def transitions(x):
    folds = {site: spoke_cosines(*site, x) for site in ((6, 3), (6, 4), TWELVE)}

    @cache
    def edge(left, right):
        mixed = int(left[0] != right[0])
        u, v = folds[left][mixed], folds[right][mixed]

        @cache
        def panel_mask(a, b):
            # The triangle identifies the two spoke endpoints. The trapezoid
            # requires a link at each of its two different endpoints.
            triangle = interval_outer_link((a, 3, b), (u, v)) is not False
            trapezoid = (interval_outer_link((a, 6), (u,)) is not False
                         and interval_outer_link((6, b), (v,)) is not False)
            return int(triangle) + 2*int(trapezoid)

        return tuple(tuple(panel_mask(p[-1], q[1]) for q in WORDS[right[1]])
                     for p in WORDS[left[1]])
    return edge


def cycles(tables):
    for first in range(len(tables[0])):
        # Only keep paths that can return to this particular starting word.
        allowed = {first}
        backwards = []
        for table in reversed(tables):
            step = [[(j, t) for j in sorted(allowed) for t in (0, 1) if row[j] & (1 << t)]
                    for row in table]
            backwards.append(step)
            allowed = {i for i, choices in enumerate(step) if choices}
        if first not in allowed:
            continue
        order = backwards[::-1]

        def walk(i, word, path):
            if i == len(order):
                yield path
                return
            for successor, panel in order[i][word]:
                yield from walk(i+1, successor, path+((word, panel),))

        yield from walk(0, first, ())


def position_orbits(n, offset, direction):
    unseen = set(range(n))
    while unseen:
        i = min(unseen)
        yield i
        while i in unseen:
            unseen.remove(i)
            i = (offset+direction*i) % n


def raw_count(seq, group):
    fixed = []
    for k, d in group:
        # All reflections in these groups fix no corner slot. A reflected
        # pair may choose either rooted word freely at its first occurrence.
        assert d == 1 or k % 2 == 1
        corners = prod(len(WORDS[seq[i][1]]) for i in position_orbits(8,k,d))
        # Both panel words are individually symmetric about their basal edge.
        edge_positions = list(position_orbits(8,k-int(d == -1),d))
        fixed.append(corners * 2**len(edge_positions))
    assert sum(fixed) % len(group) == 0
    return sum(fixed)//len(group)


def screened_assignments(cases=CASES, bins=1024):
    """Map each belt to (indexed candidate count, sorted (panels, corners) representatives)."""
    assert bins > 0 and set(_edge_words(3,3)) == set(PANELS)
    sequences = {case: sites(*case) for case in cases}
    if not sequences.keys() <= set(CASES):
        raise ValueError(f"expected belt cases from {CASES}")
    low, high = quad_domain(12, (3,3,3))
    assert REAL.lt(REAL(-5)/32, low) and REAL.lt(high, REAL(5)/32)
    # Every seed includes a 12-to-12 pair adjacent to the common mixed-edge
    # fold, so its strict parameter domain lies inside this closed cover.
    graphs = {case: set() for case in sequences}
    candidates = {case: set() for case in sequences}
    with ctx.workprec(160):
        for i in range(bins):
            x = arb(i).union(arb(i+1))*10/(32*bins) - arb(5)/32
            edge = transitions(x)
            for case, seq in sequences.items():
                graph = tuple(edge(p,q) for p,q in zip(seq, seq[1:]+seq[:1]))
                if graph not in graphs[case]:
                    graphs[case].add(graph)
                    candidates[case].update(cycles(graph))

    results = {}
    for case, seq in sequences.items():
        group = stabilizer(tuple((3,m,3) for _,m in seq))
        classes = set()
        for path in candidates[case]:
            corners = tuple(WORDS[m][w] for (_,m),(w,_) in zip(seq,path))
            panels = tuple(PANELS[t] for _,t in path)
            classes.add(min(orbit((panels, corners), group)))
        results[case] = len(candidates[case]), tuple(sorted(classes))
    return results


def census(bins=1024):
    rows = []
    for case, (indexed, classes) in screened_assignments(bins=bins).items():
        seq = sites(*case)
        group = stabilizer(tuple((3,m,3) for _,m in seq))
        rows.append({'belt': case, 'raw_orbits': raw_count(seq, group),
                     'upper_bound_indexed': indexed, 'upper_bound_orbits': len(classes)})
    return {'closed_cover': ['-5/32', '5/32'], 'bins': bins, 'belts': rows}


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
