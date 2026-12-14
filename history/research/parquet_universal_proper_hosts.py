"""Cover every at-most-twelve-site simple planar graph except full twelve-vertex triangulations.

All it takes is to hit every isomorphism type of one-edge deletion from a
twelve-vertex triangulation. Regenerate and canonicalize these shadows in one
batch. The saved 6489-host solution is verified by default; --construct makes
a fresh greedy cover and checks it. The size is an upper bound.
"""
import argparse
from collections import Counter, defaultdict
from heapq import heapify, heappop, heappush
from pathlib import Path
import json
import subprocess
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT / "output/pdf/parquet-five-face-seeds/seed-checks.zip"
DIRECTORY = ROOT / "output/parquet-universal-hosts"


def shadows(hosts):
    cards = []
    for t in hosts:
        for i, c in enumerate(t[1:], 1):
            bits = ord(c) - 63
            for shift in range(6):
                if bits & (1 << shift):
                    cards.append(t[:i] + chr(63 + bits - (1 << shift)) + t[i + 1:])
    assert len(cards) == 30 * len(hosts)
    code = subprocess.run(["labelg", "-q"], input="\n".join(cards) + "\n",
                          text=True, capture_output=True, check=True).stdout.splitlines()
    assert len(code) == len(cards)
    return {g: set(code[30 * i:30 * (i + 1)]) for i, g in enumerate(hosts)}


def greedy(deck, eligible, forced):
    selected = set(forced)
    remaining = set(eligible).difference(*(deck[t] for t in selected))
    score = {t: len(s & remaining) for t, s in deck.items()}
    heap = [(-n, t) for t, n in score.items() if n]
    heapify(heap)
    while remaining:
        current, host = heappop(heap)
        if -current != score[host]:
            continue
        selected.add(host)
        covered = remaining & deck[host]
        remaining -= covered
        touched = Counter(t for card in covered for t in eligible[card])
        for t, v in touched.items():
            score[t] -= v
            if score[t]:
                heappush(heap, (-score[t], t))
    for t in sorted(selected - forced):
        if all(any(other in selected and other != t for other in eligible[c]) for c in deck[t]):
            selected.remove(t)
    return selected


def main(construct):
    with ZipFile(ARCHIVE) as archive:
        hosts = archive.read("ports/triangulations-can.g6").decode().splitlines()
    assert len(set(hosts)) == len(hosts) == 7595
    deck = shadows(hosts)
    eligible = defaultdict(list)
    for host, cards in deck.items():
        for card in cards:
            eligible[card].append(host)
    forced = {options[0] for options in eligible.values() if len(options) == 1}
    previous = set((ROOT / "output/parquet-core-seed-search/twelve-witnessed-hosts.g6").read_text().splitlines())
    path = DIRECTORY / "proper-twelve-hosts.g6"
    if construct:
        selected = greedy(deck, eligible, forced | previous)
        path.write_text("\n".join(sorted(selected)) + "\n")
    else:
        selected = set(path.read_text().splitlines())
    assert previous <= selected <= set(hosts)
    assert set(eligible) == set().union(*(deck[t] for t in selected))
    summary = dict(twelve_vertex_triangulations=len(hosts), distinct_edge_deletions=len(eligible),
                   hosts_uniquely_required=len(forced), cover_size=len(selected),
                   hosts_outside_cover=len(hosts) - len(selected),
                   distribution_of_number_of_hosts=dict(sorted(Counter(map(len, eligible.values())).items())))
    (DIRECTORY / "proper-twelve-summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--construct", action="store_true")
    main(parser.parse_args().construct)
