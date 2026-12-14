"""Verify the degree-ten bound for pentagon sites of a required full core.

Input the project's necessary P-belt and Z first-layer lists, including the
outward interval test for a whole P collar against the measured Z layer.
The port test itself uses integers and the face incidences only. Run this
script with the same Python environment as the Z census (python-flint).
"""
from collections import Counter, defaultdict
from functools import cache
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from zipfile import ZipFile

from parquet_small_z_4455_polar import topology, WS


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output"
PENTAGONS = "parquet-pass-5.json"
Z_BELTS = "parquet-small-z-census.json.gz"
LAYERS = "parquet-small-z-4455-batch-frontier.json.gz"
CHARTS = "parquet-small-z-4455-batch-pent-intervals-d4.json.gz"


def load(name):
    raw = (OUT / name).read_bytes()
    return json.loads(gzip.decompress(raw) if name.endswith(".gz") else raw)


def residual_at_pentagon(fan):
    units = {3: 2, 4: 3, 5: 4, 6: 4}
    return 8 - sum(units[a] for a in fan)


def observations(ring, word, allowed):
    """Compare to the two readings at the long base of this Z."""
    faces = topology(ring, word)[0]
    assert faces[0][0] == (0, 1, 2, 3) and faces[0][1] == (6, 6, 3, 3)
    assert set(faces[3][0]) >= {2, 3} and faces[3][1] == (5,) * 5
    other_sites = []
    for i, (vertices, angles) in enumerate(faces):
        if i == 3:
            continue
        if angles == (5,) * 5 or (angles == (4,) * 4 and any(
                v in vertices and ring[v].count(4) == 1 for v in range(4))):
            other_sites.append(set(vertices))

    def leg_triangle(face, acute):
        vertices, _ = faces[face]
        return len(vertices) == 3 and any(set(vertices) - {acute} <= site for site in other_sites)

    leg = {2: leg_triangle(2, 2), 3: leg_triangle(4, 3)}
    opposite = any({0, 1} <= site for site in other_sites)
    for start, end in ((2, 3), (3, 2)):
        reading = 1 if start == 2 else -1
        trace = ((3, ring[start][::reading]), (3, ring[end][::reading]))
        yield trace, (leg[start], leg[end], opposite), allowed


def long_base_observations(frontier, belts, charts):
    result = []
    for key, words in frontier.items():
        ring = tuple(map(tuple, belts[key]["ring"]))
        for word, mask in words.items():
            assert mask > 0
            if WS[int(word[2])] != (5,) * 5:
                continue
            tags = charts.get(key + "/" + word, {})
            allowed = set(tags["3"]) if "3" in tags else None
            result.extend(observations(ring, word, allowed))
    return result


def side_trace(belt, i):
    """Reroot consecutive P stars at their common outside face (reverse edge)."""
    start = (5,) + belt[i]
    end = (5,) + belt[(i + 1) % 5]
    return ((end[1], end[2:] + end[:1]), (start[-1], start[:-1]))


@cache
def independence(n, banned):
    """Maximum number of cyclic ports avoiding all incompatible consecutive pairs."""
    if len(banned) == n:
        return n // 2
    cut = next(i for i in range(n) if i not in banned)
    length = 0
    cover = 0
    for k in range(1, n + 1):
        if (cut + k) % n in banned:
            length += 1
        else:
            cover += (length + 1) // 2
            length = 0
    return n - cover


def degree_bound(belt, options, shared):
    first, size = [], []
    n = 0
    for fan, sharing in zip(belt, shared):
        first.append(n)
        count = 1 if sharing else len(fan) - 1
        size.append(count)
        n += count

    menus = []
    for i, fan in enumerate(belt):
        j = (i + 1) % 5
        next_fan = belt[j]
        # Other side types and shared acute corners receive no deduction.
        if (fan[-1], next_fan[0]) != (3, 3) or shared[i] or shared[j]:
            menus.append({frozenset()})
            continue
        base = first[i] + size[i] - 1
        choices = {frozenset({base})}  # An equilateral triangle along this P side.
        for next_leg, previous_leg, short_base in options.get(side_trace(belt, i), ()):
            incompatibilities = set()
            if next_leg and len(next_fan) >= 3:
                incompatibilities.add(first[j])
            if previous_leg and len(fan) >= 3:
                incompatibilities.add(base - 1)
            if short_base:
                incompatibilities.add(base)
            choices.add(frozenset(incompatibilities))
        menus.append(choices)

    return max(independence(n, frozenset().union(*choice)) for choice in product(*menus))


def verify_chart_domains(chart_data, frontier):
    """A chart rejection applies only inside its tested fold cells.

    The archived command lists its seven --region inputs in the source manifest.
    An omitted belt/word in a region leaves the preceding domain unchanged.
    Every use of a chart below is on a subset of all applicable regions.
    """
    sources = chart_data["sources"]
    regions = {}
    for name, digest in sources.items():
        assert sha256((OUT / name).read_bytes()).hexdigest() == digest
        if name.startswith("parquet-small-z-4455-batch-"):
            regions[name] = load(name)["masks"]
    assert len(regions) == 7
    mother = load("parquet-small-z-4444-batch-frontier.json.gz")["frontier"]
    for key, words in frontier.items():
        for word, mask in words.items():
            if "3" not in chart_data["charts"].get(key + "/" + word, {}):
                continue
            assert mask & ~mother[key][word] == 0
            assert mask & ~chart_data["masks"][key][word] == 0
            tested = False
            for region in regions.values():
                if word in region.get(key, {}):
                    tested = True
                    assert mask & ~region[key][word] == 0
            assert tested


def verify_archived_maps():
    """The models removed as completed by the Z census have archived encodings."""
    absolute = OUT / "pdf/parquet-five-face-seeds/seed-checks.zip"
    with ZipFile(absolute) as archive:
        witnessed = set()
        for member in ("ports/pentagons.jsonl.gz", "ports/pfree.jsonl.gz"):
            records = gzip.decompress(archive.read(member)).splitlines()
            witnessed.update(json.loads(line)["id"] for line in records)
    assert len(witnessed) == 6325
    completed = set()
    for name, field in (
            ("parquet-small-z-models.json.gz", "maps"),
            (Z_BELTS, "new_maps"),
            ("parquet-small-z-opening-residual.json.gz", "new_maps"),
            ("parquet-small-z-3355-all-marked-ids.json.gz", "new_maps"),
            ("parquet-small-z-4444-batch-frontier.json.gz", "new_maps"),
            (LAYERS, "new_maps")):
        completed.update(load(name)[field])
    assert len(completed) == 6191 and completed <= witnessed
    return len(completed)


def main():
    closed_count = verify_archived_maps()
    frontier = load(LAYERS)["frontier"]
    chart = load(CHARTS)
    assert len(frontier) == 61
    verify_chart_domains(chart, frontier)
    observations = long_base_observations(frontier, load(Z_BELTS)["belts"], chart["charts"])
    bounds = {}
    for name, row in sorted(load(PENTAGONS)["belts"].items()):
        if "open" not in row["closure_status"] or name == "H381":
            continue
        belt = tuple(map(tuple, row["fans"]))
        if any(residual_at_pentagon(f) != f.count(4) % 2 for f in belt):
            continue
        options = defaultdict(set)
        for trace, action, allowed in observations:
            if allowed is None or name in allowed:
                options[trace].add(action)
        choices = []
        for fan in belt:
            if 5 in fan or fan.count(4) == 1:
                choices.append((True,))
            elif 4 in fan:
                choices.append((False, True))
            else:
                choices.append((False,))
        bounds[name] = max(degree_bound(belt, options, shared) for shared in product(*choices))

    counts = dict(sorted(Counter(bounds.values()).items()))
    assert counts == {6: 1, 7: 43, 8: 75, 9: 70, 10: 15}
    result = dict(sources={name: sha256((OUT / name).read_bytes()).hexdigest()
                           for name in (PENTAGONS, Z_BELTS, LAYERS, CHARTS)},
                  closed_Z_map_ids_in_archive=closed_count,
                  frontier_belts=len(frontier), frontier_words=sum(map(len, frontier.values())),
                  histogram=counts, pentagon_degree_bounds=bounds)
    (OUT / "parquet-universal-hosts/pentagon-degree-bounds.json").write_text(
        json.dumps(result, indent=2) + "\n")
    print(json.dumps(counts))


if __name__ == "__main__":
    main()
