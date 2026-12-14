"""Count the already realized dodecahedral types on each first layer of a rim.

Only choices visible to the three rooted strips and bridges are expanded.
The remaining free edge bevels and crown cuts contribute powers of two.
For a symmetric rim Burnside's formula quotients by the reflection fixing
the marked B. Diminution and the two gyration phases preserve its layer.
"""
import json
from collections import Counter
from functools import cache
from itertools import product

from parquet_rim10_family_layers import (
    BLOCKS, ROOT, corner_facet, crossing_facet, read_assignments, reflect_layer,
)
from parquet_rim10_family_markings import BLOCKS as RIM_BLOCKS
from parquet_rim10_family_markings import marked_frame, seat_extensions


@cache
def _catalogue():
    data = json.loads((ROOT / "output/parquet-rim10-arc-table.json").read_text())
    ids, reflections = read_assignments(data)
    frame = marked_frame()
    _, _, positions, bounds, _, _ = frame
    crossings = []
    for i in (0, 1, 3, 4, 6, 7):
        edge, = bounds[positions[i][1]] & bounds[positions[i + 1][1]]
        crossings.append(edge)
    counts = json.loads((ROOT / "output/parquet-rim10-families.json").read_text())
    totals = {tuple(row["rim"]):row["all_family_marked_types"] for row in counts["per_rim"]["rims"]}
    return data["orientations"], ids, reflections, frame, seat_extensions(*frame), crossings, totals


@cache
def _strip(names, thirds):
    _, ids, *_ = _catalogue()
    blocks, faces = zip(*(BLOCKS[name] for name in names))
    path = sum(blocks, ())
    words = (faces[0], corner_facet(*names[:2], thirds[0]), faces[1],
             corner_facet(*names[1:], thirds[1]), faces[2])
    corners = tuple((4,)*4 if len(star) == 3 else () for star in path)
    return ids[path, words, corners]


def _subsets(items):
    items = sorted(items)
    for bits in product((False, True), repeat=len(items)):
        yield {item for item, bit in zip(items, bits) if bit}


def _orbits(items, mirror):
    assert {mirror[x] for x in items} == items
    return (len(items) + sum(mirror[x] == x for x in items)) // 2


@cache
def known_counts(rim):
    """Map (strip ID triple, bridge word triple) to realized marked type count."""
    arcs, _, reflections, frame, setups, crossings, totals = _catalogue()
    if rim not in totals:
        raise ValueError(f"Unknown canonical rim {rim}")
    _, _, positions, bounds, mirror_edges, mirror_seats = frame
    symmetric = tuple(arcs[i-1]["reverse_id"] for i in reversed(rim)) == rim
    paths = [tuple(map(tuple, arcs[i-1]["path"])) for i in rim]
    states = [RIM_BLOCKS[p[k:k+2]] for p in paths for k in (0, 2, 4)]
    visible_seats = {seat for (_, seat), state in zip(positions, states) if state == "Q"}
    assert all((j in visible_seats) == (b == "Q") for (_, j), b in zip(positions, states))
    indexed, fixed = Counter(), Counter()
    for setup in setups[frozenset(visible_seats)]:
        if any(states[i] != "D" for i in setup["required_D_positions"]):
            continue
        deep = set(setup["deep"])
        forced = {e for j in deep for e in bounds[j]}
        free = set(setup["free_edges"])
        hidden_edges = free.difference(crossings)
        hidden_seats = set(setup["cupolas"]) - visible_seats
        invariant = symmetric and "fixed_seats" in setup
        hidden_choices = 2 ** (len(hidden_edges) + len(hidden_seats))
        # Each eligible center gives three further, disjoint constructions.
        # A removable center and an additional cupola cannot coexist with B.
        centers = len(setup.get("removable_centers", ()))
        assert not centers or not setup["cupolas"]
        weight = hidden_choices * (1 + 3*centers)
        if invariant:
            fixed_hidden = 2 ** (_orbits(hidden_edges, mirror_edges) + _orbits(hidden_seats, mirror_seats))
            fixed_weight = fixed_hidden * (1 + 3*setup.get("fixed_removable_centers", 0))
        for cut in _subsets(visible_seats):
            names = tuple(("C" if seat in cut else "W") if state == "Q"
                          else ("P" if seat in deep else state)
                          for (_, seat), state in zip(positions, states))
            bridges = tuple(crossing_facet(names[k], names[(k+1)%9], k != 8) for k in (2, 5, 8))
            cut_fixed = invariant and {mirror_seats[s] for s in cut} == cut
            for selected in _subsets(free.intersection(crossings)):
                thirds = tuple(e in forced or e in selected for e in crossings)
                strips = tuple(_strip(names[i*3:i*3+3], thirds[i*2:i*2+2]) for i in range(3))
                layer = strips, bridges
                if symmetric:
                    image = reflect_layer(layer, reflections)
                    layer = min(layer, image)
                key = tuple(i for _, i in layer[0]), layer[1]
                indexed[key] += weight
                if cut_fixed and {mirror_edges[e] for e in selected} == selected:
                    assert layer == image == (strips, bridges)
                    fixed[key] += fixed_weight
    counts = {}
    for layer, n in indexed.items():
        value, remainder = divmod(n + fixed[layer], 2 if symmetric else 1)
        assert not remainder
        counts[layer] = value
    assert sum(counts.values()) == totals[rim], "Layer counts disagree with the independent rim orbit count"
    return counts
