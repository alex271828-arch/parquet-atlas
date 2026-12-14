"""Build the construction catalogue from the grand ledger and the ordinary-root replay."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path

from parquet_dodecahedron_without_decagons import decagon_free_dodecahedra


OUT = Path(__file__).resolve().parents[1] / "output"
B = OUT / "parquet-pass-b-union"
DODECA = "The dodecahedron and its decorations"
PAIRED = "Two pentagonal rotundas"
ICO = "Midpoint cuts of the icosahedron"
CORE = "Openings of the other 5,517 pass-B cores"
EARLY = "Prisms and slabs over early mixed faces"
REMAINDER = "Other cap, belt and small-face constructions"
CHAPTERS = (DODECA, PAIRED, ICO, CORE, EARLY, REMAINDER)


def read(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as stream:
        return json.load(stream)


def stream_pass(n):
    with gzip.open(OUT / f"parquet-pass-{n}-maps.jsonl.gz", "rt") as stream:
        if n == 10:
            next(stream)
        yield from map(json.loads, stream)


def make_tree():
    ledger = read(OUT / "parquet-grand-reconciliation.json")
    passes = {r["name"]: r["types"] for r in ledger["passes"]}
    totals = defaultdict(Counter)

    def record(path, sector, count=1):
        if count:
            assert count > 0
            for end in range(len(path) + 1):
                totals[path[:end]][sector] += count

    slabs = {"mixed eleven-gon": 7, "mixed octagon": 8, "symmetric decagon": 6,
             "unequal decagon": 6, "mixed nonagon": 6}
    for seed, count in passes.items():
        if seed == "B":
            break
        record((EARLY, "Bare right prism"), seed)
        record((EARLY, "Attachments on prism walls"), seed, count - 1 - slabs.get(seed, 0))
        record((EARLY, "Triangular and trapezoidal slabs"), seed, slabs.get(seed, 0))

    d = read(B / "dodecahedral-chapter.json")
    record((DODECA, "Ordinary decorations"), "B", d["ordinary_count"])
    centers = ("Ordinary decorations", "One modified center", "Two modified centers", "Three modified centers")
    record((DODECA, centers[1]), "B", d["single_center_modes"])
    record((DODECA, centers[2]), "B", d["exceptional_counts"]["two_centers"])
    record((DODECA, "Antipodal cupola variants"), "B", d["exceptional_counts"]["antipodal_cupola"])
    late = read(OUT / "parquet-construction-roots.json.gz")
    for n, key in enumerate(("ordinary", "one_center", "two_centers", "three_centers")):
        record((DODECA, centers[n]), "C10", late["skipped_dodecahedral_C10"][key])
    small = read(OUT / "parquet-host-decoder/icosahedron-without-trapezoids.json")["types"]
    dodeca_free = {k: centers[n] for k,n in decagon_free_dodecahedra().items()}
    bare, = (k for k,r in small.items() if "dodecahedral" in r["catalogue"])
    dodeca_free[bare] = "Bare dodecahedron"

    cut_records = read(OUT / "parquet-core-seed-search/icosahedral-cuts.json")["types"]
    ico = {r["id"]: r["pentagons"] for r in cut_records if r["midpoint_type"]}
    joined = read(B / "double-wheel-vertex-families.json")["families"]
    rotunda = {core for prototype in joined.values() for core in prototype["choices"]}
    full_rotundas = {row["wheel_core"] for row in joined.values()}
    assert len(full_rotundas) == 26 and full_rotundas <= rotunda
    contacts = {core: row["components"] for row in read(B / "contact-atlas.json")["classes"]
                for core in row["cores"]}

    def core_path(core):
        if core in ico:
            n = ico[core]
            return (ICO, "1 cut vertex" if n == 1 else f"{n} cut vertices")
        if core in rotunda:
            return (PAIRED, "Full rotunda prototypes" if core in full_rotundas else "Restored pentavalent corners")
        if core in contacts:
            return (CORE, ("No pentagon contacts", "One contact component", "Two contact components")[contacts[core]])
        return None

    fibers = read(B / "ordinary-core-union.json")["fibers"]
    assert set(fibers) == set(contacts) and len(ico) == 82 and len(rotunda) == 779
    assert set(ico).isdisjoint(rotunda) and len(set(ico) - fibers.keys()) == 5
    for core, fiber in fibers.items():
        record(core_path(core), "B", fiber["types"])
    assert totals[(PAIRED, "Full rotunda prototypes")]["B"] == read(B / "core-genetics.json")["wheel_prototypes"]["pp_types"]

    caps = {r["type"]: r.get("construction") or r["cap"] for n in (20,16,12)
            for r in read(OUT / f"parquet-pass-{n}.json")["types"]}
    decagons = {r["key"]: r["family"] for r in stream_pass(10) if r["key"] in late["types"]}
    octagons = {r["type"]: r["origins"] for r in stream_pass(8)}
    hexagons = {r["id"]: r["sources"] for r in stream_pass(6)}
    host = read(OUT / "parquet-host-decoder/icosahedron-archive-membership.json.gz")["map_witnesses"]
    remaining_roots = Counter()

    def other_route(uid, sector):
        if uid in caps:
            return ("20-, 16- and 12-gon collars", caps[uid].capitalize())
        if sector == "C10":
            family = decagons[uid]
            name = {"cut cupola on remaining caps": "Cut pentagonal cupola", "PV": "Five-block P,V belt"}
            return ("Decagonal caps and belts", name.get(family, f"Uniform {family} belt"))
        if sector == "C8":
            src = octagons[uid]
            if "cube construction" in src:
                return ("Octagonal constructions", "Cube decorations")
            return ("Octagonal constructions", "Cut square cupola" if "cut cupola" in src else "Other octagonal belts")
        if sector == "C6":
            name = "Cut triangular cupola" if "cut triangular cupola" in hexagons[uid] else "Other certified hexagonal closures"
            return ("Hexagonal constructions", name)
        if sector == "Z":
            return ("Small trapezoid-bearing bodies", "Icosahedral host encoding" if host[uid] else "Other triangulated hosts")
        return ("Remaining unit-edge models", "Merge coplanar triangle pairs" if "A" in small[uid]["faces"]
                else "Ordinary regular-faced polyhedra")

    for uid, row in late["types"].items():
        parent, sector = row["core"], row["sector"]
        path = core_path(parent)
        if uid in dodeca_free:
            assert path is None and sector == "C5" and uid == parent
            path = (DODECA, dodeca_free[uid])
        if path is None:
            path = (REMAINDER, *other_route(uid, sector))
            remaining_roots[parent] += 1
        record(path, sector)
    assert totals[()] == passes and sum(totals[()].values()) == ledger["grand_total"]

    def node(path):
        names = [p[-1] for p in totals if len(p) == len(path)+1 and p[:-1] == path]
        if not path:
            assert set(names) == set(CHAPTERS)
            names = CHAPTERS
        elif path == (ICO,):
            names.sort(key=lambda s: int(s.split()[0]))
        else:
            names.sort(key=lambda s: -sum(totals[(*path,s)].values()))
        result = {"label": path[-1] if path else "Convex parquet polyhedra", "types": sum(totals[path].values()),
                  "by_pass": {s: totals[path][s] for s in passes if totals[path][s]}}
        if names:
            children = [node((*path,n)) for n in names]
            assert sum(c["types"] for c in children) == result["types"]
            result["children"] = children
        return result

    return {"tree": node(()),
            "scope": ledger["scope"].split(". ")[0] + ".",
            "ownership": "Keep the 16 early passes in their prism/slab chapter. Assign documented dodecahedral constructions and the bare dodecahedron. In the other passes assign the maximal ordinary core to its icosahedral, paired-rotunda or other pass-B family when it matches. Group residual maps by the recorded construction or host.",
            "remaining_core_fiber_sizes": dict(sorted(Counter(remaining_roots.values()).items()))}


if __name__ == "__main__":
    data = make_tree()
    (OUT / "parquet-construction-tree.json").write_text(json.dumps(data, indent=2) + "\n")
    for child in data["tree"]["children"]:
        print(f'{child["types"]:>12,}  {child["label"]}')
