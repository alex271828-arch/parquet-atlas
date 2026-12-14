"""Realized lower bounds for the orientation used by each count-first search.

On an asymmetric rim, or on one of two first layers exchanged by reflection,
every marked orbit has exactly one reading in the chosen oriented layer.
For a reflection-invariant layer, Burnside gives oriented = 2*marked - fixed.
Here fixed counts actual reflected decorations, including the three exceptional
choices of cap, separately on each full strip-and-bridge layer.
"""
import json
from collections import Counter
from functools import cache
from itertools import product

from parquet_rim10_family_layers import ROOT, crossing_facet, reflect_layer
from parquet_rim10_family_models import _catalogue, _strip, known_counts


@cache
def _family_rows():
    families = json.loads((ROOT/"output/parquet-rim10-families.json").read_text())
    return {tuple(row["rim"]):row for row in families["per_rim"]["rims"]}


def _reflection_orbits(items, reflection):
    items = set(items)
    if {reflection[item] for item in items} != items:
        raise ValueError("Reflected choices leave the prescribed set")
    return [frozenset((item, reflection[item])) for item in sorted(items) if item <= reflection[item]]


def _invariant_subsets(orbits):
    for flags in product((False, True), repeat=len(orbits)):
        yield frozenset().union(*(orbit for orbit, selected in zip(orbits,flags) if selected))


def _fixed_counts(rim, family):
    """Count fixed decorations and all oriented single-diminution choices."""
    _, _, reflections, frame, setups, crossings, _ = _catalogue()
    _, _, positions, bounds, mirror_edges, mirror_seats = frame
    states = family["blocks"].replace(" ", "")
    visible_seats = frozenset(family["fixed_visible_cupola_seats"])
    visible_cuts = list(_invariant_subsets(_reflection_orbits(visible_seats,mirror_seats)))
    fixed = Counter()
    diminished = 0
    for setup in setups[visible_seats]:
        if any(states[i] != "D" for i in setup["required_D_positions"]):
            continue
        free_edges = set(setup["free_edges"])
        centers = setup.get("removable_centers", ())
        # This sum precedes the reflection test and independently accounts for
        # all three exceptional phases in the rim-wide oriented cross-check.
        diminished += len(centers) * 2**len(free_edges)
        if "fixed_seats" not in setup:
            continue
        deep = set(setup["deep"])
        forced_edges = {edge for seat in deep for edge in bounds[seat]}
        crossing_orbits = _reflection_orbits(free_edges.intersection(crossings),mirror_edges)
        hidden_edges = _reflection_orbits(free_edges.difference(crossings),mirror_edges)
        hidden_seats = _reflection_orbits(set(setup["cupolas"])-visible_seats,mirror_seats)
        fixed_centers = sum(seat == mirror_seats[seat] for seat in centers)
        weight = 2**(len(hidden_edges) + len(hidden_seats)) * (1 + 3*fixed_centers)
        for cut in visible_cuts:
            names = tuple(("C" if seat in cut else "W") if state == "Q"
                          else ("P" if seat in deep else state)
                          for (_,seat),state in zip(positions,states,strict=True))
            bridges = tuple(crossing_facet(names[k],names[(k+1)%9],k!=8) for k in (2,5,8))
            for selected in _invariant_subsets(crossing_orbits):
                thirds = tuple(e in selected or e in forced_edges for e in crossings)
                strips = tuple(_strip(names[3*i:3*i+3],thirds[2*i:2*i+2]) for i in range(3))
                if (tuple(j for j,_ in strips) != rim or
                        reflect_layer((strips,bridges),reflections) != (strips,bridges)):
                    raise ValueError("A reflection-fixed decoration produced a different layer")
                fixed[tuple(i for _,i in strips),bridges] += weight
    return fixed, diminished


def layer_counts(rim):
    """Return counts and reflection metadata keyed by (strip indices, bridge words).

    'oriented' is the target for raw terminal leaves from ONE starting disk.
    'marked' counts types up to reversal, as in the single-rim detailed search.
    'orientations_on_canonical_rim' is two for a pair of distinct layers
    exchanged by a reflection on that rim, and one otherwise.
    """
    marked_counts = known_counts(rim)
    family = _family_rows()[rim]
    symmetric = family["reflection_symmetric"]
    if symmetric:
        _, _, reflections, *_ = _catalogue()
        fixed, diminished = _fixed_counts(rim,family)
        if not fixed.keys() <= marked_counts.keys():
            raise ValueError(f"Unlisted fixed first layers on rim {rim}")
    else:
        fixed = {}
        diminished = family["removed_cupola_marked_types"]
    result = {}
    for key, marked in marked_counts.items():
        multiplicity = 1
        symmetry = "asymmetric_rim"
        oriented = marked
        fixed_types = fixed.get(key,0)
        if symmetric:
            indices, bridges = key
            layer = tuple(zip(rim,indices,strict=True)), bridges
            if reflect_layer(layer,reflections) == layer:
                symmetry = "self_reflected_layer"
                oriented = 2*marked - fixed_types
            else:
                symmetry = "paired_layers"
                multiplicity = 2
        if not 0 <= fixed_types <= marked <= oriented:
            raise ValueError(f"Inconsistent oriented lower bound on {(rim,key)}")
        result[key] = {"oriented":oriented, "marked":marked, "reflection_fixed":fixed_types,
                       "symmetry":symmetry, "orientations_on_canonical_rim":multiplicity}
    # The published oriented column covers the ordinary dodecahedral family.
    # Count the three additional cap phases once per oriented removable center.
    oriented_rim = family["oriented_marked_closures"] + 3*diminished
    if sum(r["oriented"]*r["orientations_on_canonical_rim"] for r in result.values()) != oriented_rim:
        raise ValueError(f"Layer counts disagree with the oriented family total on {rim}")
    return result
