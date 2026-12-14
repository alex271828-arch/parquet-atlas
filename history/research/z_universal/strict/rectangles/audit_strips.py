"""Optional retrospective comparison. Not imported by the inverse search."""
from collections import Counter
from pathlib import Path
import gzip
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "openings"))
from canon import key
from compare import ARCHIVE, audit


def run(folder):
    with gzip.open(ARCHIVE, "rt") as stream:
        archive = json.load(stream)["types"]
    old = {}
    counts = Counter()
    for ref, obj in archive.items():
        fs = obj["faces"]
        p, u, has_r = audit(fs)
        if has_r and p+u < 12:
            counts[12-p-u] += 1
            if p+u == 10:
                old[key(fs)] = ref
    seen = {}
    with (folder/"types.jsonl").open() as stream:
        for line, raw in enumerate(stream, 1):
            obj = json.loads(raw)
            p, u, has_r = audit(obj["faces"])
            k = key(obj["faces"])
            if not has_r or p+u != 10 or k in seen:
                raise ValueError(line)
            seen[k] = line
    report = dict(archived_by_d=dict(sorted(counts.items())), generated=len(seen),
                  only_archive=sorted(old[k] for k in old.keys()-seen.keys()),
                  only_generated=sorted(seen[k] for k in seen.keys()-old.keys()),
                  matches=[dict(line=i, id=old[k]) for k,i in seen.items() if k in old])
    (folder/"audit.json").write_text(json.dumps(report, indent=2)+"\n")
    print({k:v for k,v in report.items() if k != "matches"})


if __name__ == "__main__":
    run(Path(sys.argv[1]))
