"""Post-hoc comparison with the old catalogue."""

from pathlib import Path
import argparse, json, sys, gzip

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from openings.compare import ARCHIVE, audit, key


def compare(out):
    old = {}
    with gzip.open(ARCHIVE) as stream:
        for name, o in json.load(stream)["types"].items():
            p, u, r = audit(o["faces"])
            if r or p + u >= 12:
                continue
            k = key(o["faces"])
            if k in old:
                raise ValueError("Duplicate in catalogue", name, old[k])
            old[k] = name
    seen = {}
    matches = []
    for i, line in enumerate((out / "types.jsonl").read_text().splitlines(), 1):
        o = json.loads(line)
        p, u, r = audit(o["faces"])
        if r or p + u >= 12 or p != o["p"] or u != o["u"]:
            raise ValueError("Wrong stratum", i)
        k = key(o["faces"])
        if k in seen:
            raise ValueError("Duplicate in generator", seen[k], i)
        seen[k] = i
        if k in old:
            matches.append(
                dict(
                    line=i, id=old[k], p=p, u=u, family=o["family"], branch=o["branch"]
                )
            )
    report = dict(
        equal=old.keys() == seen.keys(),
        catalogue=len(old),
        generated=len(seen),
        shared=len(matches),
        extra=sorted(seen[k] for k in seen.keys() - old.keys()),
        missing=sorted(old[k] for k in old.keys() - seen.keys()),
        matches=matches,
    )
    (out / "comparison.json").write_text(json.dumps(report, indent=2) + "\n")
    print({k: v for k, v in report.items() if k != "matches"})
    if not report["equal"]:
        raise SystemExit(1)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).resolve().parents[3] / "output/z-universal/strict",
    )
    compare(cli.parse_args().output)
