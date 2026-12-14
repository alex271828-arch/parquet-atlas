"""Test a Z ring for a proper bare core before enumerating any of its closures.

All ring files record exterior sectors from the incoming to the outgoing side
of the marked trapezoid. We test every entry in the 21 degree strata, retaining
the five-face alphabet. IDs in the JSON output are the four fan words, so that
row order, filtering, and nonconsecutive archive indices cause no ambiguity.
"""
from itertools import product
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output"
Z = (6, 6, 3, 3)


def read(name):
    return json.loads((OUT / (name + ".json")).read_text())


def rings():
    result = {}
    for pattern in ("4433", "4434", "3444", "3344", "3443"):
        result[pattern] = read("parquet-z-" + pattern + "-belts")["belts_up_to_reflection"]
    result["3333"] = [v["corner_states"] for v in read("parquet-z-trivalent")["ordinary_belts"]]
    result["3434"] = read("parquet-z-3434-belts")["belts"]
    result["4444"] = [v["sectors"] for v in read("parquet-z-4444-belts")["belts"]]
    for pattern, group in read("parquet-z-single-quad-belts")["patterns"].items():
        result[pattern] = group["belts"]
    for group in read("parquet-z-degree-five-angular")["patterns"]:
        pattern = "".join(map(str, group["degrees"]))
        result[pattern] = [r["ring"] for r in group["rows"] if r["status"] == "strict"]
    assert len(result) == 21
    return {pattern: [tuple(map(tuple, ring)) for ring in words
                      if all(x in (3, 4, 5, 6) for fan in ring for x in fan)]
            for pattern, words in sorted(result.items())}


def guaranteed_proper(ring, only_pentagons=False):
    """For every local rectangle selection some ownership leaves length >=4."""
    menus = []
    for i, fan in enumerate(ring):
        a, b = fan[-1], ring[(i + 1) % 4][0]
        assert a == b or {a, b} == {3, 6}
        if a == 4 and not only_pentagons:
            menus.append((0, 1))
        else:
            menus.append((int(a == 5),))
    for selected in product(*menus):
        forced = sum(bool(selected[i] or selected[i - 1]) and 5 not in fan[1:-1]
                     for i, fan in enumerate(ring))
        if forced > sum(selected):
            return False
    return True


def residual(fan):
    """Residual in units of 30 degrees of a whole vertex star."""
    angle_units = {3: 2, 4: 3, 5: 4, 6: 4}
    return 12 - sum(angle_units[x] for x in fan)


def open_traces(only_pentagons):
    single = set()
    adjacent = set()
    count = 0
    for record in read("parquet-pass-5")["belts"].values():
        # H381 is eliminated in parquet_individual_rectangle_cores.tex.
        if "open" not in record["closure_status"] or record["id"] == "H381":
            continue
        belt = tuple(map(tuple, record["fans"]))
        if only_pentagons and any(residual((5,) + w) for w in belt):
            continue
        count += 1
        for reading in (belt, tuple(w[::-1] for w in belt[::-1])):
            single.update(reading)
            adjacent.update((reading[i - 1], w) for i, w in enumerate(reading))
    assert count == (132 if only_pentagons else 244)
    return single, adjacent


def compatible(ring, single, adjacent):
    stars = [(z,) + w for z, w in zip(Z, ring)]

    def other_corners(star, i):
        return star[i + 1:] + star[:i]

    for star in stars:
        if any(other_corners(star, i) not in single for i, v in enumerate(star) if v == 5):
            return False
    for i, fan in enumerate(ring):
        if fan[-1] == 5:
            end, start = stars[(i + 1) % 4], stars[i]
            if (other_corners(end, 1), other_corners(start, len(start) - 1)) not in adjacent:
                return False
    return True


def main():
    groups = rings()
    result = {}
    for case, only_pentagons in (("general", False), ("twelve_pentagons", True)):
        single, adjacent = open_traces(only_pentagons)
        rows = {}
        for pattern, words in groups.items():
            if only_pentagons:
                # Every vertex is on a pentagon. No open P band contains the
                # star P,P,120, so the two obtuse corners have one P each.
                words = [r for r in words if all(5 in w and residual((z,) + w) == 0
                         and (z != 6 or w.count(5) == 1) for z, w in zip(Z, r))]
            proper = [r for r in words if guaranteed_proper(r, only_pentagons)]
            consistent = [r for r in words if compatible(r, single, adjacent)]
            potential = [r for r in consistent if r not in proper]
            rows[pattern] = dict(tested=len(words), guaranteed_proper=proper,
                                 compatible=len(consistent), undecided=potential)
        result[case] = rows
        print(case, sum(row["tested"] for row in rows.values()),
              sum(len(row["guaranteed_proper"]) for row in rows.values()),
              sum(row["compatible"] for row in rows.values()),
              sum(len(row["undecided"]) for row in rows.values()))
    target = OUT / "parquet-universal-hosts/z-ring-perimeter.json"
    target.write_text(json.dumps(result, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
