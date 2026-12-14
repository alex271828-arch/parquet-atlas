"""Check every tight-core embedding certificate using only the standard library."""
import gzip
from pathlib import Path


DIRECTORY = Path(__file__).resolve().parents[1] / "output/parquet-universal-hosts"


def edges(code):
    n = ord(code[0]) - 63
    assert n == 12 and len(code) == 12
    for v in range(n):
        for u in range(v):
            bit = v * (v - 1) // 2 + u
            if (ord(code[1 + bit // 6]) - 63) & (1 << (5 - bit % 6)):
                yield u, v


def main():
    tight = set((DIRECTORY / "pentagon-free-tight-graphs.g6").read_text().splitlines())
    hosts = {s: set(edges(s)) for s in
             (DIRECTORY / "pentagon-free-tight-16.g6").read_text().splitlines()}
    all_hosts = set((DIRECTORY / "pentagon-free-reduced-hosts.g6").read_text().splitlines())
    assert len(hosts) == 16 and len(all_hosts) == 483 and hosts.keys() <= all_hosts
    seen = set()
    with gzip.open(DIRECTORY / "pentagon-free-tight-embeddings.txt.gz", "rt") as proofs:
        for line in proofs:
            code, host, perm = line.split()
            assert code not in seen
            seen.add(code)
            p = [ord(c) - ord("A") for c in perm]
            assert sorted(p) == list(range(12))
            assert all(tuple(sorted((p[u], p[v]))) in hosts[host] for u, v in edges(code))
    assert seen == tight and len(seen) == 7135
    print(f"Verified all {len(seen)} twelve-vertex permutations in {len(hosts)} hosts")


if __name__ == "__main__":
    main()
