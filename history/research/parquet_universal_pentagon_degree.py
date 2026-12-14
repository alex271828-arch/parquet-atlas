"""Bound the forced degree of a marked pentagon in a required triangulation.

The inputs are the classified angular belts and the necessary trapezoid-ring
test. At a rectangle corner we permit either local selection even when this
would disagree with the choice at another corner; the maximization remains
an upper bound.
"""
from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path


OUTPUT = Path(__file__).resolve().parents[1] / "output"
UNITS = {3: 2, 4: 3, 5: 4, 6: 4}


def long_base_licenses(ring_classes):
    pairs = defaultdict(set)
    for data in ring_classes.values():
        for raw in data["undecided"]:
            ring = tuple(map(tuple, raw))
            reflected = tuple(fan[::-1] for fan in
                              (ring[1], ring[0], ring[3], ring[2]))
            for oriented in (ring, reflected):
                if oriented[2][-1] == oriented[3][0] == 5:
                    left = oriented[3][1:] + (3,)
                    right = (3,) + oriented[2][:-1]
                    pairs[left, right].add(ring)
    return pairs


def degree_bound(fans, licenses, rectangles_allowed):
    menus = []
    for fan in fans:
        other_pentagons = fan.count(5)
        choices = {other_pentagons}
        if rectangles_allowed and 4 in fan:
            # Further selected rectangles can only decrease the token count.
            choices.add(other_pentagons + 1)
        menus.append(choices)
    best = -1
    for shared in product(*menus):
        darts = [len(fan) - 1 if count == 0 else max(2 - count, 0)
                 for fan, count in zip(fans, shared)]
        total = sum(darts)
        identifications = 0
        for j, face in enumerate(fans):
            i = j - 1
            if fans[i][-1] == face[0] == 5 and shared[i] == shared[j] == 1:
                # These two corners give the same neighboring pentagon.
                total -= 1
            if (not shared[i] and not shared[j] and fans[i][-1] == face[0] == 3
                    and (fans[i], face) not in licenses):
                # A long-base trapezoid is impossible here, forcing a triangle.
                identifications += 1
        if identifications == 5 and darts == [1] * 5:
            identifications = 4
        best = max(best, total - identifications)
    return best


def main():
    inventory = json.loads((OUTPUT / "parquet-pass-5.json").read_text())["belts"]
    belts = [row for row in inventory.values()
             if "open" in row["closure_status"] and row["id"] != "H381"]
    folder = OUTPUT / "parquet-universal-hosts"
    classes = json.loads((folder / "z-ring-perimeter.json").read_text())
    output = {}
    for mode, rings in classes.items():
        licenses = long_base_licenses(rings)
        allow_rectangles = mode == "general"
        rows = {}
        compatible_rings = set()
        for row in belts:
            fans = tuple(map(tuple, row["fans"]))
            if not allow_rectangles and any(sum(UNITS[x] for x in fan) != 8
                                            for fan in fans):
                continue
            bound = degree_bound(fans, licenses, allow_rectangles)
            rows[row["id"]] = bound
            if bound >= 11:
                for j, right in enumerate(fans):
                    compatible_rings.update(licenses.get((fans[j - 1], right), ()))
        output[mode] = dict(belt_bounds=rows,
                            possible_hub_trapezoid_rings=sorted(compatible_rings))
        print(mode, dict(sorted(Counter(rows.values()).items())), len(compatible_rings))
    (folder / "pentagon-degree.json").write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    main()
