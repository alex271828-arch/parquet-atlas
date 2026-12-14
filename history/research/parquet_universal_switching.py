"""List all low-degree hosts and the five further hosts in the switching proof."""
from collections import defaultdict
import json
from zipfile import ZipFile

from parquet_universal_proper_hosts import ARCHIVE, DIRECTORY, ROOT, shadows


def degree_sequence(graph6):
    assert graph6[0] == "K"
    degrees = [0] * 12
    bits = "".join(format(ord(c) - 63, "06b") for c in graph6[1:])
    position = 0
    for j in range(1, 12):
        for i in range(j):
            if bits[position] == "1":
                degrees[i] += 1
                degrees[j] += 1
            position += 1
    return degrees


def main():
    with ZipFile(ARCHIVE) as archive:
        hosts = archive.read("ports/triangulations-can.g6").decode().splitlines()
    assert len(set(hosts)) == len(hosts) == 7595
    degree = {g: degree_sequence(g) for g in hosts}
    regular = {g for g in hosts if 11 not in degree[g]}
    double, = (g for g in hosts if degree[g].count(11) == 2)
    extensions = defaultdict(set)
    for host, cards in shadows(hosts).items():
        for card in cards:
            extensions[card].add(host)
    assert len(extensions) == 108597
    high_only = {g: choices for g, choices in extensions.items() if regular.isdisjoint(choices)}
    exceptions = {g: sorted(choices) for g, choices in high_only.items()
                  if 11 not in degree_sequence(g)}
    assert (len(regular), len(high_only), len(exceptions)) == (7367, 2095, 5)
    assert all(len(choices) == 1 for choices in exceptions.values())
    needed = {choices[0] for choices in exceptions.values()}
    assert len(needed) == 4 and double not in needed
    keep = regular | needed | {double}
    witnessed = ROOT / "output/parquet-core-seed-search/twelve-witnessed-hosts.g6"
    assert set(witnessed.read_text().splitlines()) <= keep
    assert len(keep) == 7372
    (DIRECTORY / "universal-degree-ten.g6").write_text("\n".join(sorted(keep)) + "\n")
    report = dict(double_hub=double, required_high_degree=sorted(needed), exceptions=exceptions)
    (DIRECTORY / "universal-degree-ten-exceptions.json").write_text(
        json.dumps(report, sort_keys=True, indent=2) + "\n")
    print(f"{len(regular)} low-degree hosts and {len(keep) - len(regular)} exceptions")


if __name__ == "__main__":
    main()
