"""Enumerate the decorated dodecahedra and compare the global and rim-by-rim counts."""
import argparse
import json
from pathlib import Path

from parquet_rim10_diminished import census as diminished_geometry
from parquet_rim10_family_layers import census as layer_census
from parquet_rim10_removed_cupola import removed_cupola_orbits
from parquet_rim10_family_geometry import census as geometry_checks
from parquet_rim10_family_markings import census as marked_census
from parquet_rim10_family_orbits import collapsed_family_orbits


ROOT = Path(__file__).resolve().parents[1]


def census():
    table = json.loads((ROOT/"output/parquet-rim10-arc-table.json").read_text())
    global_counts = collapsed_family_orbits()
    marked = marked_census()
    by_family = global_counts["counts_by_deep_cupolas_and_cuts"]
    def family(row):
        return row["deep"], row["cupolas"], row["cut"]
    assert {family(r):r["marked_B_types"] for r in by_family if r["marked_B_types"]} == {
        family(r):r["marked"] for r in marked["marked_by_deep_cupolas_and_cuts"] if r["marked"]}
    assert {tuple(r["rim"]) for r in marked["rims"]} == {
        tuple(r["rim"]) for r in table["joined_rims"]["admitted_rims"]}
    assert all(r["marked_closures_up_to_reflection"] > 0 for r in marked["rims"])
    assert global_counts["marked_B_types"] == marked["marked_types"]
    removed = removed_cupola_orbits()
    assert removed["marked_B_types"] == marked["removed_cupola_marked_types"]
    new_families = ("uncapped_diminution", "whole_gyrated_cupola", "cut_gyrated_cupola")
    total = global_counts["unmarked_types"] + len(new_families)*removed["unmarked_types"]
    total_marked = marked["marked_types"] + len(new_families)*removed["marked_B_types"]
    assert total_marked == sum(r["all_family_marked_types"] for r in marked["rims"])
    layers = layer_census()
    return {"scope":"Exact within the decorated dodecahedral families. "
                    "Other closures of these angular rims have not been excluded.",
            "closed_unmarked_types_in_families":total,"marked_types":total_marked,
            "number_of_rims":len(marked["rims"]),"first_layer_words":layers,
            "augmented_core_counts_by_family":by_family,
            "additional_families":[{"family":name,"unmarked_types":removed["unmarked_types"],
                "marked_types":removed["marked_B_types"]} for name in new_families],
            "removed_cupola_orbits":removed,"geometry":geometry_checks(),
            "removed_and_gyrated_cupola_examples":diminished_geometry(),
            "global_orbits":global_counts,"per_rim":marked}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rim", nargs=3, type=int, metavar=("A","M","C"),
                        help="look up a canonical rim in the saved family census")
    args = parser.parse_args()
    if args.rim:
        saved = json.loads((ROOT/"output/parquet-rim10-families.json").read_text())
        row = next((r for r in saved["per_rim"]["rims"] if r["rim"] == args.rim), None)
        if row is None:
            parser.error("this triple is not one of the 1,258 canonical rims")
        words = next(r for r in saved["first_layer_words"]["rims"] if r["rim"] == args.rim)
        result = {"first_layer_words":words, "marked_closures":row}
    else:
        result = census()
    print(json.dumps(result,indent=1))
