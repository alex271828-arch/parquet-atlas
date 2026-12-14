"""List angle-compatible tight cores and verify sixteen universal hosts for them."""
from collections import Counter, defaultdict
from pathlib import Path
import gzip
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import networkx as nx

from parquet_universal_pfree_hosts import Completion, OUT, ROOT, ZIP, canonical, graph6


def rank(code):
    graph = nx.from_graph6_bytes(code.encode())
    return tuple(sorted(dict(graph.degree).values(), reverse=True)), code


def shadows(host, forbidden):
    graphs = set()

    def visit(selected, available):
        degrees = [(m & ~selected).bit_count() for m in host.spokes]
        if min(degrees) < 3:
            return
        if any((m & available).bit_count() < d - 5 for m, d in zip(host.spokes, degrees)):
            return
        if max(degrees) <= 5 and host.angle_feasible(selected, degrees):
            graphs.add(graph6([e for i, e in enumerate(host.edges) if not (selected >> i) & 1]))
        while available:
            bit = available & -available
            available ^= bit
            e = bit.bit_length() - 1
            visit(selected | bit, available & ~host.blocks[e])

    visit(0, ((1 << len(host.edges)) - 1) & ~forbidden)
    return graphs


def embedding(graph, host):
    neighbor_masks = [sum(1 << w for w in host[v]) for v in range(12)]
    candidates = [sum(1 << w for w in host if host.degree[w] >= graph.degree[v]) for v in range(12)]
    images = [-1] * 12

    def visit(remaining, allowed):
        if not remaining:
            return True
        v = min(remaining, key=lambda w: (allowed[w].bit_count(), -graph.degree[w], w))
        rest = remaining - {v}
        mask = allowed[v]
        while mask:
            bit = mask & -mask
            mask ^= bit
            z = bit.bit_length() - 1
            next_allowed = list(allowed)
            for w in rest:
                next_allowed[w] &= ~bit
                if graph.has_edge(v, w):
                    next_allowed[w] &= neighbor_masks[z]
            if all(next_allowed[w] for w in rest) and visit(rest, next_allowed):
                images[v] = z
                return True
        return False

    assert visit(set(range(12)), candidates)
    assert set(images) == set(range(12))
    assert all(host.has_edge(images[u], images[v]) for u, v in graph.edges)
    return images


def main():
    with ZipFile(ZIP) as archive:
        full = archive.read("ports/triangulations-can.g6").decode().splitlines()
        matcher_source = archive.read("ports/cover_tri.cpp")
    ranks = {s: rank(s) for s in full}
    universe = set()
    eligible = (OUT / "pentagon-free-tight-hosts.g6").read_text().splitlines()
    for code in eligible:
        host = Completion(code)
        flips = canonical(host.flips.values()) if host.flips else []
        locked = sum(1 << e for e, s in zip(host.flips, flips) if ranks[s] < ranks[code])
        universe.update(canonical(shadows(host, locked)))
    targets = OUT / "pentagon-free-tight-graphs.g6"
    targets.write_text("\n".join(sorted(universe)) + "\n")
    with TemporaryDirectory() as folder:
        source = Path(folder) / "match.cpp"
        source.write_bytes(matcher_source)
        matcher = Path(folder) / "match"
        subprocess.run(["c++", "-O3", "-std=c++17", source, "-o", matcher], check=True)
        small = OUT / "pentagon-free-tight-16.g6"
        selected = set(small.read_text().splitlines())
        assert selected <= set(eligible)

        def assignments(hosts):
            out = subprocess.run([matcher, targets, hosts], capture_output=True, text=True, check=True)
            assigned = {}
            for line in out.stdout.splitlines():
                h, *keys = line.split()
                for key in keys:
                    assigned.setdefault(int(key), h)
            return assigned

        matches = assignments(small)
        assert set(matches) == set(range(len(universe)))
        parsed = {s: nx.from_graph6_bytes(s.encode()) for s in selected}
        entries = []
        for i, s in enumerate(sorted(universe)):
            host = matches[i]
            perm = embedding(nx.from_graph6_bytes(s.encode()), parsed[host])
            entries.append(s + " " + host + " " + "".join(chr(65 + j) for j in perm))
        (OUT / "pentagon-free-tight-embeddings.txt.gz").write_bytes(
            gzip.compress(("\n".join(entries) + "\n").encode(), mtime=0))
        empirical_hits = len(assignments(ROOT / "output/parquet-core-seed-search/twelve-witnessed-hosts.g6"))
    # Any smaller core embeds in an order-eleven triangulation.
    extensions = defaultdict(set)
    from parquet_universal_eleven_hosts import deletion_cards
    deck = [(s, card) for s in full for _, card in deletion_cards(s)]
    for (s, _), key in zip(deck, canonical(card for _, card in deck)):
        extensions[key].add(s)
    assert len(extensions) == 1249
    fixed = selected.copy()
    selected.update((OUT / "eleven-sites-hosts.g6").read_text().splitlines())
    cards_by_host = defaultdict(list)
    for key, options in extensions.items():
        for s in options:
            cards_by_host[s].append(key)
    covered = Counter(key for s in selected for key in cards_by_host[s])
    for s in sorted(selected - fixed, key=lambda h: (len(cards_by_host[h]), h)):
        if all(covered[key] >= 2 for key in cards_by_host[s]):
            selected.remove(s)
            covered.subtract(cards_by_host[s])
    assert all(selected & opts for opts in extensions.values())
    (OUT / "pentagon-free-reduced-hosts.g6").write_text("\n".join(sorted(selected)) + "\n")
    print(len(universe), "tight angle-compatible bare graphs, all covered by sixteen hosts")
    print(empirical_hits, "of these graphs covered by the twelve archival hosts")
    print(len(selected), "hosts including the smaller-core extensions")


if __name__ == "__main__":
    main()
