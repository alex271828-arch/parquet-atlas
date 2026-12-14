"""Construct and validate the complete work list before a count-first sweep."""
import json
from collections import defaultdict

from parquet_rim10_family_layers import ROOT, joined_layers, read_assignments, reflect_layer
from parquet_rim10_sweep_counts import layer_counts


RIM_COUNT = 1258
LAYER_COUNT = 60491
UNMARKED_BASELINE = 22848864


def plan_rows():
    """Yield (global ID, rim, index on rim, complete layer key, target counts).

    Both indices start at one. The independent angular join and the family
    orbit records are checked before exposing any work to a checkpoint.
    """
    arcs = json.loads((ROOT/"output/parquet-rim10-arc-table.json").read_text())
    census = json.loads((ROOT/"output/parquet-rim10-families.json").read_text())
    ledger = census["first_layer_words"]
    layers_by_rim = defaultdict(set)
    for strips,bridges in joined_layers(arcs):
        layers_by_rim[tuple(arc for arc,_ in strips)].add((strips,bridges))
    admitted = [tuple(row["rim"]) for row in arcs["joined_rims"]["admitted_rims"]]
    rim_records = {tuple(row["rim"]):row for row in ledger["rims"]}
    family_rims = {tuple(row["rim"]) for row in census["per_rim"]["rims"]}
    if (set(admitted) != set(layers_by_rim) or family_rims != set(layers_by_rim)
            or set(rim_records) != set(layers_by_rim)
            or any(len(rows) != RIM_COUNT for rows in (admitted,layers_by_rim,ledger["rims"],census["per_rim"]["rims"]))
            or census["number_of_rims"] != RIM_COUNT or ledger["angular_rims"] != RIM_COUNT):
        raise ValueError("The angular and family rim inventories disagree")

    baseline = census["global_orbits"]["unmarked_types"] + sum(
        row["unmarked_types"] for row in census["additional_families"])
    if baseline != UNMARKED_BASELINE or census["closed_unmarked_types_in_families"] != baseline:
        raise ValueError("The unmarked family baseline differs from the saved orbit total")

    _, reflections = read_assignments(arcs)
    rows = []
    oriented_layer_total = 0
    marked_total = 0
    for rim in sorted(layers_by_rim):
        layer_readings = layers_by_rim[rim]
        mirror_rim = tuple(arcs["orientations"][i-1]["reverse_id"] for i in reversed(rim))
        symmetric = mirror_rim == rim
        record = rim_records[rim]
        if (symmetric != record["reflection_symmetric_rim"] or
                (not symmetric and mirror_rim in layers_by_rim)):
            raise ValueError(f"Rim reflection disagrees with the family inventory on {rim}")
        canonical_keys = set()
        fixed = 0
        for layer in layer_readings:
            if symmetric:
                mirror = reflect_layer(layer,reflections)
                if mirror not in layer_readings:
                    raise ValueError(f"Missing reflected angular layer on {rim}")
                fixed += mirror == layer
                layer = min(layer,mirror)
            strips,bridges = layer
            canonical_keys.add((tuple(i for _,i in strips),bridges))
        counts = layer_counts(rim)
        if (canonical_keys != counts.keys() or len(canonical_keys) != record["up_to_reflection"]
                or fixed != record["fixed_assignments"] or len(layer_readings) != record["assignments_in_fixed_rim_orientation"]
                or sum(r["orientations_on_canonical_rim"] for r in counts.values()) != len(layer_readings)):
            raise ValueError(f"Independent oriented first-layer lists disagree on {rim}")
        for index,key in enumerate(sorted(canonical_keys),1):
            rows.append((len(rows)+1, rim, index, key, counts[key]))
        oriented_layer_total += len(layer_readings)
        marked_total += sum(r["marked"] for r in counts.values())
    if (len(rows) != LAYER_COUNT or ledger["layers_up_to_reflection"] != len(rows)
            or oriented_layer_total != ledger["fixed_rim_orientation_layers"]
            or marked_total != census["marked_types"] or marked_total != census["per_rim"]["all_family_marked_types"]):
        raise ValueError("The full sweep does not reproduce the saved layer and marked orbit totals")
    yield from rows
