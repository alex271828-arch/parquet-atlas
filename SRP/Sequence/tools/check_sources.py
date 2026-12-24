"""Check the distribution and, optionally, its script index against the AMS-LaTeX paper."""
import argparse
import csv
import hashlib
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def paper_names(source):
    section = 0
    for line in source.splitlines():
        if line.startswith(r"\section{"):
            section += 1
        if not section:
            continue
        line = line.replace(r"\_", "_").replace("-{}-", "--")
        # plantri is a bibliographic reference. Replay is an option.
        for name in re.findall(r"\\texttt\{([^{}]+)\}", line.split("%", 1)[0]):
            if name not in ("plantri", "--replay"):
                yield section, name


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--paper", type=Path, help="compare named programs by section with local LaTeX source")
    args = cli.parse_args()
    checks = {}
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        expected, name = line.split("  ", 1)
        path = ROOT / name
        if name in checks or not path.is_file() or path.is_symlink():
            raise ValueError(f"Missing, duplicate or linked file {name!r}")
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Changed file {name!r}")
        checks[name] = expected
    print(f"{len(checks):,} distribution checksums verified.")
    with (ROOT / "paper-scripts.csv").open(newline="") as stream:
        index = list(csv.DictReader(stream))
    pairs = set()
    for row in index:
        key = (int(row["section"]), row["name"])
        if (row["path"] not in checks or key in pairs
                or not ("/" + row["path"]).endswith("/" + key[1].split()[0])):
            raise ValueError(row)
        pairs.add(key)
    print(f"{len({r['path'] for r in index})} distinct paper files present.")
    if args.paper:
        names = set(paper_names(args.paper.read_text()))
        if names != pairs:
            raise ValueError(f"Missing from index {names-pairs}, absent from paper {pairs-names}")
        print("Paper and script index agree by section.")


if __name__ == "__main__":
    main()
