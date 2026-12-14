"""Compare maximal ordinary contractions in the later passes with the pass-B cores.

Run with python3.10 research/parquet_construction_roots.py. The earlier mixed
passes, B itself, and the separately owned dodecahedral C10 recipes are outside
this register. All keys identify full unmarked corner-labelled maps.
"""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from zipfile import ZipFile

from parquet_c20_collar import cut_antiprism
from parquet_rim10_search_topology import map_code
from parquet_sixty_q27_contract_maps import contract
from parquet_sixty_trivalent_sweep import fingerprint


OUT = Path(__file__).resolve().parents[1] / "output"
B = OUT / "parquet-pass-b-union"
Z = OUT / "parquet-small-z-4455-search/pass-z-final/pass-z-catalogue.json.gz"
NO_Z = OUT / "parquet-host-decoder/icosahedron-without-trapezoids.json"
SMALL_FACES = OUT / "pdf/parquet-five-face-seeds/seed-checks.zip"
DODECAHEDRAL_RECIPES = {"ordinary", "one_center", "two_centers", "three_centers"}


def read(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as stream:
        return json.load(stream)


def catalogue():
    ledger = read(OUT / "parquet-grand-reconciliation.json")
    expected = {row["name"]: row["types"] for row in ledger["passes"]}
    standards = set(ledger["small_budget_standard_ids"].values())
    residual = set(read(B / "ordinary-core-union.json")["fibers"])
    ico = set(read(B / "icosahedral-vertex-families.json")["core_of_subset_orbit"].values())
    rotundas = set().union(*(set(row["choices"]) for row in
                            read(B / "double-wheel-vertex-families.json")["families"].values()))
    assert ico.isdisjoint(rotundas) and ico | rotundas <= residual
    assert (len(ico), len(rotundas), len(residual)) == (77, 779, 6373)
    output = {}
    counts = defaultdict(Counter)

    def enter(sector, uid, darts):
        assert uid not in output and fingerprint(darts) == uid
        # contract also inverts the contraction and compares the complete dart map.
        core, count = contract(darts)
        parent = fingerprint(core)
        family = ("icosahedron" if parent in ico else "paired_rotundas" if parent in rotundas
                  else "other_B_core" if parent in residual else "unmatched")
        output[uid] = dict(sector=sector, core=parent, family=family, opened_sites=count)
        counts[sector][family] += 1

    def faces(sector, uid, facets):
        enter(sector, uid, map_code(facets, None))

    for n in (20, 16, 12):
        caps = read(OUT / f"parquet-c{n}-direct-caps.json")
        sector = f"C{n}"
        if n == 20:
            for row in caps["rows"]:
                for model in row["realized"].values():
                    rim_face, *cap = model["faces"]
                    faces(sector, model["closed"], cut_antiprism(cap, rim_face[0]))
        else:
            for uid, model in caps["models"].items():
                faces(sector, uid, model["faces"])
        owners = {r["type"] for r in read(OUT / f"parquet-pass-{n}.json")["types"]}
        assert owners == {k for k,v in output.items() if v["sector"] == sector}

    with gzip.open(OUT / "parquet-pass-10-maps.jsonl.gz", "rt") as stream:
        header = json.loads(next(stream))
        skipped = Counter()
        for line in stream:
            row = json.loads(line)
            if row["family"] in DODECAHEDRAL_RECIPES:
                skipped[row["family"]] += 1
            else:
                enter("C10", row["key"], tuple(map(tuple, row["darts"])))
        assert skipped == {k:header["families"][k] for k in DODECAHEDRAL_RECIPES}
    for n, key, flag in ((8,"type","standard_family"), (6,"id","standard")):
        with gzip.open(OUT / f"parquet-pass-{n}-maps.jsonl.gz", "rt") as stream:
            for line in stream:
                row = json.loads(line)
                if not row[flag]:
                    faces(f"C{n}", row[key], row["faces"])

    for uid, row in read(Z)["types"].items():
        faces("Z", uid, row["faces"])
    small = read(NO_Z)["types"]
    sectors = (("P","C5"), ("A","A"), ("R","C4"), ("T","C3"))
    with ZipFile(SMALL_FACES) as archive:
        for part in ("pentagons", "pfree"):
            with archive.open(f"ports/{part}.jsonl.gz") as raw, gzip.GzipFile(fileobj=raw) as stream:
                for line in stream:
                    row = json.loads(line)
                    uid = row["id"]
                    if uid in small and uid not in standards:
                        sector = next(s for label,s in sectors if label in small[uid]["faces"])
                        faces(sector, uid, row["faces"])
    assert set(small) - standards <= output.keys() and standards.isdisjoint(output)
    for sector, totals in counts.items():
        assert sum(totals.values()) + (sum(skipped.values()) if sector == "C10" else 0) == expected[sector]

    # Independent construction witnesses from the earlier reduced pentagon run.
    for uid, witness in read(OUT / "parquet-c5-core-models.json.gz").items():
        assert output[uid]["core"] == witness["core"]
        assert output[uid]["opened_sites"] == witness["mask"].bit_count()
    return dict(scope="C20 through C3 after B, outside four standard families, "
                      "excluding the four separately owned dodecahedral C10 recipe groups.",
                by_sector=dict(counts), skipped_dodecahedral_C10=skipped, types=output)


if __name__ == "__main__":
    data = catalogue()
    # Sorting also permits byte-for-byte reproducible compression.
    path = OUT / "parquet-construction-roots.json.gz"
    payload = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path.write_bytes(gzip.compress(payload, compresslevel=6, mtime=0))
    print(json.dumps(data["by_sector"], indent=2))
