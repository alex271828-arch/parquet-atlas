"""Verify a 470-host cover of all connected simple planar graphs on at most eleven sites.

The twelve archived hosts are included. Regenerate all triangulations independently
with the project's plantri source. Check n<11 by direct subgraph matching, and use
the degree-three deletion criterion to verify the 1,249 order-eleven targets.
"""
from collections import Counter
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile


ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "output/parquet-core-seed-search/twelve-witnessed-hosts.g6"
DIRECTORY = ROOT / "output/parquet-universal-hosts"
SEEDS = ROOT / "output/pdf/parquet-five-face-seeds/seed-checks.zip"


def canonical(graphs):
    data = "\n".join(graphs) + "\n"
    process = subprocess.run(["labelg", "-q"], input=data, text=True,
                             capture_output=True, check=True)
    return process.stdout.splitlines()


def deletion_cards(graph):
    n = ord(graph[0]) - 63
    assert n == 12
    edges = []
    degree = Counter()
    for j in range(n):
        for i in range(j):
            k = j * (j - 1) // 2 + i
            if (ord(graph[1 + k // 6]) - 63) & (1 << (5 - k % 6)):
                edges.append((i, j))
                degree.update((i, j))
    assert len(edges) == 30
    for v in degree:
        if degree[v] == 3:
            card = [63] * 10
            for i, j in edges:
                if v in (i, j):
                    continue
                a, b = i - (i > v), j - (j > v)
                k = b * (b - 1) // 2 + a
                card[k // 6] += 1 << (5 - k % 6)
            yield v, "J" + "".join(map(chr, card))


def main():
    base = sorted(BASE.read_text().splitlines())
    hosts = set((DIRECTORY / "eleven-sites-hosts.g6").read_text().splitlines())
    assert len(hosts) == 470 and set(base) <= hosts
    with TemporaryDirectory() as temporary:
        temp = Path(temporary)
        plantri = temp / "plantri"
        subprocess.run(["cc", "-O3", ROOT / "research/vendor/plantri55/plantri.c",
                        "-o", plantri], capture_output=True, check=True)
        with ZipFile(SEEDS) as archive:
            cpp = temp / "match.cpp"
            cpp.write_bytes(archive.read("ports/cover_tri.cpp"))
        match = temp / "match"
        subprocess.run(["c++", "-O3", "-std=c++17", cpp, "-o", match], check=True)

        def triangulations(n):
            code = subprocess.run([plantri, "-g", str(n)], check=True, text=True,
                                  capture_output=True).stdout.splitlines()
            return sorted(canonical(code))

        def covered(graphs):
            targets = temp / "targets.g6"
            targets.write_text("\n".join(graphs) + "\n")
            rows = subprocess.run([match, targets, BASE], text=True, capture_output=True,
                                  check=True).stdout.splitlines()
            return {graphs[int(i)] for row in rows for i in row.split()[1:]}

        assert hosts <= set(triangulations(12))
        table = {}
        for n in range(4, 12):
            graphs = triangulations(n)
            table[n] = [len(graphs), len(covered(graphs))]
        assert table[11] == [1249, 17]
        targets = set(graphs)

        raw = subprocess.run(["geng", "-cq", "7"], capture_output=True, check=True).stdout
        planar = subprocess.run(["planarg", "-q"], input=raw, capture_output=True,
                                check=True).stdout.decode().splitlines()
        planar = canonical(planar)
        missing = sorted(set(planar) - covered(planar))
        assert len(planar) == 646 and len(missing) == 9

    cards = [(h, v, c) for h in sorted(hosts) for v, c in deletion_cards(h)]
    normalized = canonical(c for _, _, c in cards)
    first = {}
    for (h, v, _), code in zip(cards, normalized, strict=True):
        first.setdefault(code, (h, v))
    assert set(first) == targets
    summary = dict(target_count=len(targets), host_count=len(hosts),
                   includes_archived_host_count=len(base), degree_three_card_witnesses=first,
                   order_and_coverage_by_original_hosts=table,
                   original_hosts_missing_connected_planar_seven=missing)
    (DIRECTORY / "eleven-sites-certificate.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("Order, number of triangulations, number covered by the 12 archived hosts")
    for n, (count, hits) in table.items():
        print(n, count, hits)
    print("All 7-site connected planar graphs:", len(planar), "uncovered:", len(missing))
    print(len(hosts), "hosts cover all", len(first), "order-eleven triangulations")


if __name__ == "__main__":
    main()
