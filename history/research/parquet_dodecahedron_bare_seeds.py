"""Enumerate the bare graphs of the dodecahedron for all choices of corner owner."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import subprocess


def graphs():
    # Icosahedral vertices in cyclic order on two staggered pentagonal rings.
    edges = set()
    for i in range(5):
        top, bottom = 1 + i, 6 + i
        pairs = [(0, top), (11, bottom), (top, 1 + (i + 1) % 5),
                 (bottom, 6 + (i + 1) % 5), (top, bottom), (top, 6 + (i - 1) % 5)]
        edges.update(tuple(sorted(e)) for e in pairs)
    triangles = [set(t) for t in combinations(range(12), 3)
                 if all(e in edges for e in combinations(t, 2))]
    assert len(edges) == 30 and len(triangles) == 20
    # The graph6 payload has exactly 66 bits for n=12.
    def edge_bit(e):
        u, v = e
        return 1 << (65 - v * (v - 1) // 2 - u)

    neighbors = [[] for _ in triangles]
    for i, j in combinations(range(20), 2):
        shared = triangles[i] & triangles[j]
        if len(shared) == 2:
            bit = edge_bit(sorted(shared))
            neighbors[i].append((j, bit))
            neighbors[j].append((i, bit))

    def match(remaining, graph):
        if not remaining:
            yield "K" + "".join(chr(63 + ((graph >> k) & 63)) for k in range(60, -1, -6))
            return
        i = (remaining & -remaining).bit_length() - 1
        rest = remaining ^ (1 << i)
        yield from match(rest, graph)
        for j, bit in neighbors[i]:
            if rest & (1 << j):
                yield from match(rest ^ (1 << j), graph ^ bit)

    yield from match((1 << 20) - 1, sum(edge_bit(e) for e in edges))


def main():
    labeled = list(graphs())
    assert len(labeled) == len(set(labeled))
    data = "\n".join(labeled) + "\n"
    result = subprocess.run(["labelg", "-q"], input=data, text=True, capture_output=True, check=True)
    canonical = sorted(set(result.stdout.splitlines()))
    histogram = Counter(30 - sum((ord(c) - 63).bit_count() for c in g[1:]) for g in canonical)
    directory = Path(__file__).resolve().parents[1] / "output" / "parquet-core-seed-search"
    directory.mkdir(exist_ok=True)
    (directory / "dodecahedron-bare.g6").write_text("\n".join(canonical) + "\n")
    print(len(labeled), "labeled matchings;", len(canonical), "nonisomorphic bare graphs")
    print("Missing edges and bare graphs", dict(sorted(histogram.items())))


if __name__ == "__main__":
    main()
