"""Check coverage and scope of the closed lists and the pentagon interval filter.

This reconciles prior enumeration results. The geometric exclusions are
proved by the cited census papers and their own certificates.
"""
from collections import Counter
from gzip import GzipFile
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output"
DIRECTORY = OUT / "parquet-universal-hosts"


def read(path):
    with GzipFile(OUT / (path + ".json.gz")) as source:
        return json.load(source)


def main():
    with ZipFile(OUT / "pdf/parquet-five-face-seeds/seed-checks.zip") as archive:
        witnessed = set()
        for filename in ("pentagons", "pfree"):
            with GzipFile(fileobj=archive.open("ports/" + filename + ".jsonl.gz")) as stream:
                witnessed.update(json.loads(line)["id"] for line in stream)
    assert len(witnessed) == 6325
    sources = [
        ("parquet-small-z-models", "maps"),
        ("parquet-small-z-census", "new_maps"),
        ("parquet-small-z-opening-residual", "new_maps"),
        ("parquet-small-z-3355-all-marked-ids", "new_maps"),
        ("parquet-small-z-4444-batch-frontier", "new_maps"),
        ("parquet-small-z-4455-batch-additions", "new_maps"),
    ]
    closed = set().union(*(set(read(filename)[key]) for filename, key in sources))
    assert len(closed) == 6191 and closed <= witnessed

    inventory = json.loads((OUT / "parquet-pass-5.json").read_text())["belts"]
    assert len(inventory) == 900
    exhausted = {k: v for k, v in inventory.items() if "open" not in v["closure_status"]}
    assert all(v["closure_status"] in ("exhausted with closures", "excluded")
               for v in exhausted.values())
    closed_p = {code for v in exhausted.values() for code in v["types"]}
    assert closed_p <= witnessed
    exceptional = {k: v for k, v in inventory.items() if [4, 3, 4] in v["fans"]}
    states = Counter(v["closure_status"] for v in exceptional.values())
    assert states == {"excluded": 20, "exhausted with closures": 4, "open": 1}
    assert [k for k, v in exceptional.items() if "open" in v["closure_status"]] == ["H381"]
    assert len({code for v in exceptional.values() for code in v["types"]}) == 119
    replay = subprocess.run([sys.executable, str(ROOT / "research/parquet_individual_rectangle_h381.py"),
                             "--precision", "160"], check=True, capture_output=True, text=True)
    assert "Fraction of parameter interval excluded 1\n" in replay.stdout

    projection = read("parquet-small-z-3355-aa-frontier-projection")
    assert projection["condition"] == "The AA paired seed gives zero additional bodies."
    name = "parquet-small-z-3355-aa-exhaustion"
    caps = read(name)
    verdict = read("parquet-small-z-3355-aa-verdicts")
    assert verdict["census_sha256"] == sha256((OUT / (name + ".json.gz")).read_bytes()).hexdigest()
    assert caps["words"] == ["85050000"] * 2 and caps["seed"] == "AA"
    assert caps["open"] == 0 and caps["original_open"] == caps["exhausted"] == verdict["branches_exhausted"] == 240
    assert len(caps["previously_exhausted_controls"]) == 35
    assert not verdict["unknown_maps"] and not verdict["undecided_lengths"] and not verdict["registered"]

    frontier = read("parquet-small-z-4455-batch-frontier")["frontier"]
    assert Counter(k.split(".")[0] for k in frontier) == {"4444": 7, "4455": 54}
    assert sum(map(len, frontier.values())) == 510
    charts = read("parquet-small-z-4455-batch-pent-intervals-d4")
    mother = read("parquet-small-z-4444-batch-frontier")["frontier"]
    regions = []
    for filename, checksum in charts["sources"].items():
        assert sha256((OUT / filename).read_bytes()).hexdigest() == checksum
        if filename.startswith("parquet-small-z-4455-batch-"):
            regions.append(read(filename.removesuffix(".json.gz"))["masks"])
    assert len(regions) == 7
    rows = [(k, w, m) for k, words in frontier.items() for w, m in words.items() if w[2] == "5"]
    assert len(rows) == 58 and len({k for k, _, _ in rows}) == 4
    assert sum(m.bit_count() for _, _, m in rows) == 1017
    for key, word, mask in rows:
        assert key.startswith("4455.") and "3" in charts["charts"][key + "/" + word]
        assert not mask & ~charts["masks"][key][word]
        scope = mother[key][word]
        for region in regions:
            scope &= region.get(key, {}).get(word, scope)
        assert not mask & ~scope
    result = dict(witnessed_archive=len(witnessed), closed_z_maps=len(closed),
                  exhausted_p_belts=len(exhausted), exhausted_p_maps=len(closed_p),
                  exceptional_434_maps=119, h381_covered_fraction=1, aa_controls=35,
                  aa_exhausted=240, aa_open=0, z_belts=61, z_words=510,
                  long_base_p_words=len(rows), long_base_p_word_cells=1017,
                  chart_region_masks_checked=len(regions))
    (DIRECTORY / "census-input-check.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
