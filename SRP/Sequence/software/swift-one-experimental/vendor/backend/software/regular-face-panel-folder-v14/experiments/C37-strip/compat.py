"""Bound allowable fold cosines by transferring a finished frontier to each isomorphic strip."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import json
import sys

import networkx as nx

HERE = Path(__file__).resolve().parent
SIZE = 512


def fold_bins(inverse, lower, upper):
    low = max(lower, -upper, 0)
    high = max(abs(lower), abs(upper))
    def index(x):
        z = SIZE * (x*x if inverse else 1) / (1 + x*x)
        return min(SIZE - 1, int(z))
    return sorted((index(low), index(high)))


def transfer(frontier, destination):
    # Each marked pixel is a superset of the surviving two cosines. Fractions keep
    # grid boundaries exact, including both t=0 and the point at infinity.
    grid = [bytearray(SIZE) for _ in range(SIZE)]
    @lru_cache(maxsize=None)
    def bins(inv, level, ix, hinge):
        lo = Fraction(ix, 2**level)
        hi = Fraction(ix+1, 2**level)
        if hinge:
            lo, hi = 2*lo-1, 2*hi-1
        return fold_bins(inv, lo, hi)
    counts = Counter()
    with frontier.open() as f:
        for line in f:
            iu, it, word, level, x, y = map(int, line.split())
            a, b = bins(iu, level, x, False)
            c, d = bins(it, level, y, True)
            fill = bytes([1]) * (d-c+1)
            for row in range(a, b+1):
                grid[row][c:d+1] = fill
            counts[level] += 1
    size = sum(map(sum, grid))
    with destination.open('wb') as f:
        for row in grid:
            f.write(row)
    return dict(cells=sum(counts.values()), levels=dict(counts), pixels=size, size=SIZE)


def mapped_pairs():
    model = json.loads((HERE/'model.json').read_text())
    faces = model['faces']
    def boundary(f):
        return frozenset(frozenset((a,b)) for a,b in zip(f, f[1:]+f[:1]))
    surface = {boundary(f) for f in faces}
    graph = nx.Graph()
    graph.add_edges_from(tuple(e) for cycle in surface for e in cycle)
    pairs = set()
    for g in nx.isomorphism.GraphMatcher(graph, graph).isomorphisms_iter():
        if {boundary([g[v] for v in f]) for f in faces} == surface:
            pairs.add(tuple(g[v] for v in (9,15,8,24)))
    assert (9,15,8,24) in pairs
    return sorted(pairs)


if __name__ == '__main__':
    frontier, dest = map(Path, sys.argv[1:])
    print(transfer(frontier, dest))
    maps = mapped_pairs()
    print(len(maps), 'fold-pair charts')
    rows = ',\n'.join('{' + ','.join(map(str,r)) + '}' for r in maps)
    (HERE/'strip_maps.hpp').write_text('static const int mapped_folds[][4]={' + rows + '};\n')
