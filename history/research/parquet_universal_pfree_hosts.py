"""Generate a universal host list for pentagon-free five-face parquet polyhedra.

Requires NetworkX, nauty's labelg, and the complete order-12 triangulation file
in seed-checks.zip. A tight core has triangular and quadrangular faces and
admits corner angles 60 or 120 degrees summing to 300 at each site.
"""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import subprocess
from zipfile import ZipFile

import networkx as nx


ROOT = Path(__file__).resolve().parents[1]
ZIP = ROOT / "output/pdf/parquet-five-face-seeds/seed-checks.zip"
OUT = ROOT / "output/parquet-universal-hosts"


def edge(a, b):
    return (a, b) if a < b else (b, a)


def graph6(edges, n=12):
    data = [63] * ((n * (n - 1) // 2 + 5) // 6)
    for a, b in edges:
        k = b * (b - 1) // 2 + a
        data[k // 6] += 1 << (5 - k % 6)
    return chr(n + 63) + "".join(map(chr, data))


def canonical(graphs):
    p = subprocess.run(["labelg", "-q"], input="\n".join(graphs) + "\n",
                       text=True, capture_output=True, check=True)
    return p.stdout.splitlines()


def indices(bits):
    while bits:
        low = bits & -bits
        yield low.bit_length() - 1
        bits ^= low


class Completion:
    """Edges of the host may be diagonals of face-disjoint triangle pairs."""

    def __init__(self, code):
        graph = nx.from_graph6_bytes(code.encode())
        planar, em = nx.check_planarity(graph)
        assert planar
        self.edges = sorted(edge(u, v) for u, v in graph.edges)
        index = {e: j for j, e in enumerate(self.edges)}
        self.spokes = [sum(1 << index[edge(u, v)] for v in graph[u]) for u in range(12)]
        self.rank = tuple(sorted((m.bit_count() for m in self.spokes), reverse=True)), code
        self.blocks = []
        self.quads = []
        self.flips = {}
        all_edges = set(self.edges)
        for i, (a, b) in enumerate(self.edges):
            c, d = em[a][b]["cw"], em[a][b]["ccw"]
            self.quads.append((a, b, c, d))
            sides = [edge(x, y) for x in (a, b) for y in (c, d)]
            self.blocks.append((1 << i) | sum(1 << index[e] for e in sides))
            if edge(c, d) not in all_edges:
                self.flips[i] = graph6(all_edges - {(a, b)} | {edge(c, d)})
        self.cards = []
        for u in graph:
            if graph.degree[u] == 3:
                self.cards.append(graph6([(a - (a > u), b - (b > u)) for a, b in self.edges
                                          if u not in (a, b)], 11))

    def angle_feasible(self, selected, degree):
        # Split the two units of obtuse angle of each quad onto distinct corners.
        residual = [5 - d for d in degree]
        quads = [tuple(u for u in self.quads[e] if residual[u]) for e in indices(selected)]
        if any(len(q) < 2 for q in quads):
            return False
        quads.sort(key=len)

        def label(at):
            if at == len(quads):
                return not any(residual)
            for a, b in combinations(quads[at], 2):
                if residual[a] and residual[b]:
                    residual[a] -= 1
                    residual[b] -= 1
                    if label(at + 1):
                        return True
                    residual[a] += 1
                    residual[b] += 1
            return False

        return label(0)

    def feasible(self, forbidden):
        # First meet all upper degree bounds, branching on a violated vertex.
        # Then optionally remove more admissible diagonals until the angles fit.
        def extend(selected, blocked, start=0):
            degree = [(em & ~selected).bit_count() for em in self.spokes]
            if min(degree) < 3:
                return False
            best = None
            for v, d in enumerate(degree):
                if d <= 5:
                    continue
                choices = []
                for cand in combinations(indices(self.spokes[v] & ~blocked), d - 5):
                    new, bad = selected, blocked
                    for e in cand:
                        if (bad >> e) & 1:
                            break
                        new |= 1 << e
                        bad |= self.blocks[e]
                    else:
                        choices.append((new, bad))
                if not choices:
                    return False
                if best is None or len(choices) < len(best):
                    best = choices
            if best is not None:
                return any(extend(new, bad) for new, bad in best)
            if self.angle_feasible(selected, degree):
                return True
            for e in range(start, len(self.edges)):
                if not ((blocked >> e) & 1):
                    if extend(selected | (1 << e), blocked | self.blocks[e], e + 1):
                        return True
            return False

        return extend(0, forbidden)


def main():
    with ZipFile(ZIP) as archive:
        codes = archive.read("ports/triangulations-can.g6").decode().splitlines()
    assert len(codes) == len(set(codes)) == 7595
    hosts = [Completion(code) for code in codes]
    ranks = {s: h.rank for s, h in zip(codes, hosts)}
    flips = iter(canonical(s for h in hosts for s in h.flips.values()))
    cards = iter(canonical(s for h in hosts for s in h.cards))
    extensions = defaultdict(set)
    tight = set()
    for code, host in zip(codes, hosts):
        forbidden = sum(1 << e for e in host.flips if ranks[next(flips)] < host.rank)
        if host.feasible(forbidden):
            tight.add(code)
        for _ in host.cards:
            extensions[next(cards)].add(code)
    assert len(extensions) == 1249
    assert next(flips, None) is None and next(cards, None) is None
    chosen = tight.copy()
    missing = [opts for opts in extensions.values() if not (chosen & opts)]
    while missing:
        votes = Counter(code for opts in missing for code in opts)
        winner = min(votes, key=lambda s: (-votes[s], s))
        chosen.add(winner)
        missing = [opts for opts in missing if winner not in opts]
    assert all(chosen & opts for opts in extensions.values())
    OUT.mkdir(parents=True, exist_ok=True)
    for fname, values in (("pentagon-free-tight-hosts.g6", tight),
                          ("pentagon-free-hosts.g6", chosen)):
        (OUT / fname).write_text("\n".join(sorted(values)) + "\n")
    print(f"{len(tight)} tight-core hosts, {len(chosen)} hosts including all smaller cores")


if __name__ == "__main__":
    main()
