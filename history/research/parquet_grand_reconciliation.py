"""Reconcile the completed PP passes. Run with python3 from any directory."""

from collections import Counter
import gzip
import json
from pathlib import Path

from parquet_face_domains import FACES, canonical_face


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output"
Z_DIR = "small-z-4455-search/pass-z-final/"


def read(source):
    path = OUT / ("parquet-" + source)
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as f:
        return json.load(f)


def rows(source):
    with gzip.open(OUT / ("parquet-" + source), "rt") as f:
        for line in f:
            yield json.loads(line)


def reconcile():
    passes = []

    def add(name, word, count, source):
        passes.append(dict(name=name, word=list(word), types=count, evidence=source))

    def field(name, word, filename, key):
        data = read(filename + ".json")
        add(name, word, data[key], "output/parquet-" + filename + ".json")

    field("F", (5,30,6,6,30,30,6,6,30), "f-cap-witnesses", "distinct_unmarked_types")
    add("30-heptagon", (5,30,3,30,30,3,30), 1, "research/parquet_heptagon_belt.py")
    tilt = read("one-tilt-closures.json")
    for name in ("O", "H"):
        # The unique upright prism is separate from the four one-tilt closures.
        caps = [r for r in tilt["types"] if r["seed"] == name]
        assert len({r["unmarked_map_sha256"] for r in caps}) == tilt["distinct_unmarked_types_per_seed"][name]
        add(name, tilt["seeds"][name], 1 + len(caps), "research/parquet_one_tilt_closures.tex")
    field("Hp", (6,6,30,5,5,5,30), "hp-witnesses", "number_of_verified_unmarked_types")
    field("mixed eleven-gon", (6,)+(12,)*10, "eleven-closures", "unmarked_closed_types")
    field("mixed octagon", (6,6,12,12)*2, "octagon-closures", "distinct_unmarked_closed_types")
    symmetric = read("decagon-333-closures.json")
    add("symmetric decagon", symmetric["seed"], 1 + symmetric["distinct_unmarked_closed_types"],
        "research/parquet_decagon_trivalent_closures.tex")

    # Track the old slab types that appear again with a different marked facet.
    seen_slabs = {r["unmarked_map_sha256"] for d in (read("octagon-closures.json"), symmetric)
                  for r in d["types"]}
    for name, source in (("unequal decagon", "unequal-decagon-closures"), ("mixed nonagon", "nonagon-333-closures")):
        d = read(source + ".json")
        later = set()
        for r in d["types"]:
            key = r["unmarked_map_sha256"]
            assert (key in seen_slabs) == bool(r["excluded_face_words_present"])
            assert key not in later
            later.add(key)
        new = len(later - seen_slabs)
        assert new == d["new_unmarked_closed_types"]
        # The unequal-decagon register already includes its prism. The nonagon
        # file is specifically the (3,3,3) register and omits its (4,4) prism.
        add(name, d["seed"], new + int(name == "mixed nonagon"), "output/parquet-" + source + ".json")
        seen_slabs.update(later)

    for name, source, key in (
        ("right octagon", "right-octagon-closures", "distinct_unmarked_closed_types"),
        ("P", "pentagon-belts", "distinct_unmarked_closed_types"),
        ("K", "k-classification", "total_unmarked_types"),
        ("G", "right-heptagon-closures", "closed_unmarked_types"),
        ("S", "symmetric-hexagon-closures", "closed_unmarked_types"),
        ("W", "acute-heptagon-closures", "closed_unmarked_types"),
    ):
        d = read(source + ".json")
        excluded = d.get("excluded_nonconstant_words", d.get("excluded_face_words"))
        assert {canonical_face(tuple(w)) for w in excluded} == {canonical_face(tuple(r["word"])) for r in passes}
        add(name, d["seed"], d[key], "output/parquet-" + source + ".json")
    early = sum(r["types"] for r in passes)

    b = read("pass-b-union/classification.json")
    assert b["complete"]
    assert sum(x["first_owner"] for x in b["by_degree_pattern"].values()) == b["distinct_types"]
    assert sum(b["by_disjoint_construction_source"].values()) == b["distinct_types"]
    add("B", (3,6,6,6,6), b["distinct_types"], "output/parquet-pass-b-union/classification.json")

    high_ids = set()
    for n, key in ((20,"closed_types"), (16,"closed_types"), (12,"closed_types"),
                   (10,"unmarked_nonfamily"), (8,"unmarked_nonfamily"), (6,"outside_standard")):
        name = f"pass-{n}" + ("-closure-counts" if n == 10 else "")
        d = read(name + ".json")
        if n >= 12:
            keys = [r["type"] for r in d["types"]]
        elif n == 10:
            stream = rows("pass-10-maps.jsonl.gz")
            assert next(stream)["types"] == d[key]
            keys = [r["key"] for r in stream]
        else:
            standard_field, id_field = ("standard_family","type") if n == 8 else ("standard","id")
            keys = [r[id_field] for r in rows(f"pass-{n}-maps.jsonl.gz") if not r[standard_field]]
        assert len(keys) == len(set(keys)) == d[key] and high_ids.isdisjoint(keys)
        high_ids.update(keys)
        add(f"C{n}", (n,)*n, len(keys), "output/parquet-" + name + ".json")

    z = read(Z_DIR + "pass-z-catalogue.json.gz")["types"]
    receipt = read(Z_DIR + "reconciliation.json.gz")
    assert receipt["status"] == "exhausted" and receipt["finite_register_complete"]
    assert not receipt["open_roots"] and not receipt["pending_geometry_receipts"]
    assert len(z) == receipt["certified"]
    zword, aword = (3,3,6,6), (3,6,3,6)
    small_words = {zword, aword, (3,)*3, (4,)*4, (5,)*5}
    for r in z.values():
        words = [canonical_face(tuple(w)) for _,w in r["faces"]]
        assert zword in words and set(words) <= small_words and words.count((5,)*5) == r["pentagons"]
    add("Z", zword, len(z), "output/parquet-" + Z_DIR + "pass-z-catalogue.json.gz")

    source = "host-decoder/icosahedron-without-trapezoids.json"
    small = read(source)["types"]
    assert set(z).isdisjoint(small) and high_ids.isdisjoint(z) and high_ids.isdisjoint(small)
    p_and_z = {k for k,r in z.items() if r["pentagons"]}
    p_no_z = {k for k,r in small.items() if "P" in r["faces"]}
    old = [r["id"] for r in rows("pass-5-maps.jsonl.gz")]
    assert len(old) == len(set(old)) and set(old) == p_and_z | p_no_z

    standard_names = {f"{n}-{family}" for n in (3,4,5) for family in ("prism","antiprism")}
    identified_standards = {}
    counts = Counter()
    for k,r in small.items():
        names = standard_names.intersection(r["catalogue"])
        if names:
            assert len(names) == 1 and names.isdisjoint(identified_standards)
            identified_standards[names.pop()] = k
        else:
            owner = next(x for x in ("P","A","R","T") if x in r["faces"])
            counts[owner] += 1
    assert set(identified_standards) == standard_names
    for owner, name, word in (("P","C5",(5,)*5), ("A","A",aword), ("R","C4",(4,)*4), ("T","C3",(3,)*3)):
        add(name, word, counts[owner], "output/parquet-" + source)

    mixed_words = [canonical_face(tuple(r["word"])) for r in passes if len(set(r["word"])) > 1]
    assert len(mixed_words) == len(FACES) and set(mixed_words) == {canonical_face(w) for w in FACES}
    assert all((ROOT / r["evidence"]).is_file() for r in passes)
    return {
        "scope": "Convex PP types outside the four standard families, up to reflection. First listed face word present owns the type.",
        "passes": passes,
        "subtotals": {"before_B": early, "B": b["distinct_types"], "C20_through_C6": len(high_ids),
                      "Z": len(z), "after_Z": sum(counts.values())},
        "old_pentagon_register": {"total": len(old), "in_Z": len(p_and_z), "without_Z": len(p_no_z)},
        "small_budget_standard_ids": identified_standards,
        "grand_total": sum(r["types"] for r in passes),
    }


if __name__ == "__main__":
    ledger = reconcile()
    (OUT / "parquet-grand-reconciliation.json").write_text(json.dumps(ledger, indent=2) + "\n")
    print(f'{len(ledger["passes"])} passes; {ledger["grand_total"]:,} types outside the four families.')
