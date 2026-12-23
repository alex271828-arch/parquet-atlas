"""Reproduce the intrinsic field degrees of the 1,176 finite Atlas bodies."""

import argparse
from collections import Counter
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

for key in (
    "OPENBLAS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
):
    os.environ[key] = "1"
folder = Path(__file__).resolve().parent
root = folder.parents[1]
sys.path.insert(0, str(root / "software/swift-coordinates"))
if not __debug__:
    raise RuntimeError("Run without -O to enable the exact checks.")
import ordinary, radicals, eleven, check46, check64, check69


def finite_tables():
    path = root / "output/atlas-1.62"
    raw = (path / "SRP Atlas.html").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == json.loads((path / "summary.json").read_bytes())["html_sha256"]
    )
    shapes = json.loads(
        raw.split(b'id="srp-atlas-data">', 1)[1].split(b"</script>", 1)[0]
    )["shapes"]
    tab = {}
    for shape in shapes:
        for r in shape["realizations"]:
            name = r["identifier"]
            partner = r.get("mirror_identifier", name)
            if int(r["number"]) <= int(partner.rsplit(".", 1)[-1]):
                tab[name] = r["exact_coordinate_display"]
    assert len(tab) == 1176
    return tab


def main():
    args = argparse.ArgumentParser()
    args.add_argument(
        "--csv", type=Path, help="Write one representative of each full class"
    )
    opts = args.parse_args()
    tab = finite_tables()
    res = check46.verify46(tab)
    special = check64.verify()
    res["4.[64].2"] = special["squared_distances"]
    assert special["length_AK"] == 120
    ids = ("4.[69].2", "4.[69].5")
    res.update(dict.fromkeys(ids, check69.verify69(*(tab[i] for i in ids))))
    print("Table 5", res)
    res.update(eleven.rings({n: t for n, t in tab.items() if n.startswith("11.")}))
    separate = {
        "5.[143].1",
        "5.[143].2",
        "4.[55].2",
        "3.[9].3",
        *(f"4.[46].{i}" for i in (1, 3, 4, 6, 7, 9)),
        *(f"4.[57].{i}" for i in (3, 4)),
        *(f"4.[61].{i}" for i in (2, 3)),
    }
    for n in sorted(separate):
        res[n] = radicals.hard(tab, n)
        print(n, res[n])
    for n, t in tab.items():
        if n not in res:
            res[n] = ordinary.degree(t)
    assert res.keys() == tab.keys()
    print("degree, number of full classes")
    for k, count in sorted(Counter(res.values()).items()):
        print(k, count)
    if opts.csv:
        with opts.csv.open("w", newline="") as out:
            writer = csv.writer(out)
            writer.writerow(["atlas_representative", "squared_distance_field_degree"])
            for n in tab:
                writer.writerow([n, res[n]])


if __name__ == "__main__":
    main()
