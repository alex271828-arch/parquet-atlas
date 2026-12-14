"""Check the face-closure parametrization of the paired-rotunda branch.

Run with python3.10 research/parquet_rotunda_openings.py.  For each core,
count opening orbits using intrinsic face lengths alone.  Every realized
type supplies such an orbit, and contraction makes the map injective.
Equality with the independently certified census in each fiber proves
sufficiency for these cores, with no restriction on the census pass.
"""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path

from parquet_sixty_43334_194_intrinsic import constrain, opening_constraints
from parquet_sixty_43334_194_prior import Diagram
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_q27_independent_core_openings import vertex_actions


OUT = Path(__file__).resolve().parents[1] / "output"
PASS_B = OUT / "parquet-pass-b-union"


def read(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as stream:
        return json.load(stream)


def opening_orbits(code):
    topology = CoreTopology(code)
    rules = opening_constraints(code)
    assert rules["status"] == "complete"
    sites = tuple(sorted(topology.optional))
    assert sites == rules["site_vertex_darts"]
    bit = {v: 1 << i for i, v in enumerate(sites)}
    diagram = Diagram(len(sites))
    feasible = constrain(diagram, 1, rules)

    # A fixed opening subset is constant on each cycle of the induced action.
    fixed = []
    for action in vertex_actions(topology):
        region = feasible
        for v in sites:
            if action[v] == v:
                continue
            pair = bit[v] | bit[action[v]]
            equal = diagram.any([diagram.cube(pair, 0), diagram.cube(0, pair)])
            region = diagram.apply(region, equal, True)
        fixed.append(diagram.count(region))
    count, remainder = divmod(sum(fixed), len(fixed))
    assert remainder == 0
    return count, diagram.count(feasible), len(sites)


def verify():
    families = read(PASS_B / "double-wheel-vertex-families.json")["families"]
    prototypes = read(PASS_B / "birotunda-core-genetics.json")["members"]
    codes = read(PASS_B / "residual-core-codes.json.gz")
    census = read(PASS_B / "ordinary-core-union.json")["fibers"]
    later = read(OUT / "parquet-construction-roots.json.gz")["types"]
    later_counts = Counter(row["core"] for row in later.values())
    assert {f["wheel_core"] for f in families.values()} == set(prototypes)

    seen = set()
    totals = defaultdict(Counter)
    for family in families.values():
        key = family["wheel_core"]
        prototype = prototypes[key]
        wheel = CoreTopology(codes[key])
        contacts = [{face for _, face in pair} for pair in wheel.optional.values()]
        assert len(contacts) == 20
        assert set(family["choices"]) == set(family["wheel_face_choices"])
        for core, restored in family["wheel_face_choices"].items():
            assert core not in seen
            seen.add(core)
            count, labelled, n = opening_orbits(codes[core])
            assert n == sum(pair.isdisjoint(restored) for pair in contacts)
            reference = census[core]["types"] + later_counts[core]
            assert count == reference, (core, count, reference)
            totals[len(restored)].update(cores=1, types=count, free=int(labelled == 2**n))
            if not restored:
                name = "".join("0+-"[s] for s in prototype.get("representative", []))
                if not name:
                    name = (prototype["construction"], prototype["rim_shift"])
                print(name, "labelled openings", labelled, "orbits", count)

    for number, row in sorted(totals.items()):
        print(number, "restored", dict(row))
    total = sum(totals.values(), Counter())
    assert len(families) == 26 and len(seen) == 779
    assert total["types"] == 17_463_561
    print("All paired rotundas", dict(total))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the verification assertions")
    verify()
