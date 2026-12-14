"""Check the finite pentagon-belt reduction and construct the covers in its register."""
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path


OUTPUT = Path(__file__).resolve().parents[1] / "output"
ANGLE_UNITS = {3: 2, 4: 3, 5: 4, 6: 4}  # 30-degree units after replacing 108 by 120


def cover(faces):
    stars = defaultdict(list)
    neighbors = defaultdict(list)
    rectangles = set()
    pentagons = set()
    for face, (ring, angles) in enumerate(faces):
        if angles == [4] * 4:
            rectangles.add(face)
        if angles == [5] * 5:
            pentagons.add(face)
        for j, vertex in enumerate(ring):
            stars[vertex].append(angles[j])
            neighbors[tuple(sorted((ring[j - 1], vertex)))].append(face)
    assert all(len(adjacent) == 2 for adjacent in neighbors.values())
    ordinary = {vertex for vertex, angles in stars.items() if 5 not in angles}
    residual = {vertex: 12 - sum(ANGLE_UNITS[a] for a in angles)
                for vertex, angles in stars.items()}
    assert min(residual.values()) >= 0 and sum(residual.values()) == 24 - 2 * len(pentagons)
    light = {vertex for vertex in ordinary if residual[vertex] == 1}
    selected = set(pentagons)
    marks = Counter()
    for face in rectangles:
        ring = faces[face][0]
        flags = [rectangles.issuperset(neighbors[tuple(sorted((ring[j - 1], v)))])
                 for j, v in enumerate(ring)]
        marked = {v for j, v in enumerate(ring) if flags[j] == flags[(j + 1) % 4]}
        assert len(marked) in (0, 2, 4)
        marks.update(marked)
        if marked & light:
            selected.add(face)
    exceptional = any(count > residual[v] for v, count in marks.items())
    covered = {v for face in selected for v in faces[face][0]}
    singletons = stars.keys() - covered
    assert singletons <= ordinary and singletons.isdisjoint(light)
    assert covered | singletons == stars.keys()
    return len(selected) + len(singletons), exceptional


def main():
    with (OUTPUT / "parquet-pass-5.json").open() as stream:
        belts = json.load(stream)["belts"]
    relevant = [belt for belt in belts.values() if [4, 3, 4] in belt["fans"]]
    states = Counter(belt["closure_status"] for belt in relevant)
    assert len(belts) == 900 and states == {"excluded": 20, "exhausted with closures": 4, "open": 1}
    assert [belt["id"] for belt in relevant if belt["closure_status"] == "open"] == ["H381"]
    closed = {belt["id"]: len(belt["types"]) for belt in relevant if belt["types"]}
    assert closed == {"Q640": 1, "Q982": 4, "Q985": 2, "Q1005": 118}
    exception_ids = {key for belt in relevant for key in belt["types"]}
    found = set()
    histogram = Counter()
    with gzip.open(OUTPUT / "parquet-pass-5-maps.jsonl.gz", "rt") as stream:
        for line in stream:
            row = json.loads(line)
            count, exceptional = cover(row["faces"])
            assert count <= 12
            assert exceptional == (row["id"] in exception_ids)
            if exceptional:
                assert row["id"] not in found
                found.add(row["id"])
                histogram[count] += 1
    assert found == exception_ids and len(found) == 119
    print("Belts with the exterior fan 434:", dict(states))
    print("Closed belt multiplicities:", closed)
    print("Distinct exceptional types:", len(found))
    print("Site counts for the explicit covers:", dict(sorted(histogram.items())))


if __name__ == "__main__":
    main()
