"""Optional structural check on the independently enumerated deficit 12."""
from collections import Counter
from pathlib import Path
import argparse
import json
from certify import HERE, check
from reduce_maps import reductions, signature, key


def run(folder):
    answers = [json.loads(l) for l in (folder / "verdicts12.jsonl").read_text().splitlines()]
    shapes = [json.loads(l)["faces"] for l in (folder / "positive.jsonl").read_text().splitlines()
              if json.loads(l)["d"] == 12]
    check(len(answers) == len(shapes))
    counts = Counter()
    exceptions = []
    with (folder / "terminal.jsonl").open("w") as stream:
        for i, (fs, answer) in enumerate(zip(shapes, answers), 1):
            check(answer["line"] == i and answer["map_code"] == key(fs))
            witness = next(reductions(fs), None)
            entry = dict(line=i, verdict=answer["status"])
            if witness:
                code, parent, zero = witness
                entry.update(parent_if_realized=code, zero=zero)
            else:
                entry.update(parent_if_realized=None)
            counts["parent_if_realized" if witness else "terminal_if_realized", answer["status"]] += 1
            if not witness and answer["status"] == "realized":
                exceptions.append(dict(line=i, faces=fs, signature=signature(fs)))
            print(json.dumps(entry, separators=(",", ":")), file=stream)
    report = dict(counts={g:{s:counts[g,s] for s in ("realized", "interval", "flat")}
                          for g in ("parent_if_realized", "terminal_if_realized")},
                  terminal_maps=exceptions)
    print(report["counts"])
    (folder / "terminal-summary.json").write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=HERE.parents[3] / "output/z-universal/strict/growth")
    run(parser.parse_args().folder)
