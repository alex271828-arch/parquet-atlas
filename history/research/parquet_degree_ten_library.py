"""Cover every proper core and all full twelve-vertex triangulations of degree at most ten.

Without --construct, verify the listed cover directly by canonical one-edge
deletions. With --construct use a binary program only to find a small witness.
"""
import argparse
from collections import defaultdict
from pathlib import Path
import networkx as nx

from parquet_rigid_host_lifts import all_hosts, DIRECTORY, ROOT
from parquet_universal_proper_hosts import shadows


def main(construct):
    hosts = all_hosts()
    deck = shadows(hosts)
    low = {h for h in hosts if max(dict(nx.from_graph6_bytes(h.encode()).degree).values()) <= 10}
    twelve = set((ROOT/'output/parquet-core-seed-search/twelve-witnessed-hosts.g6').read_text().splitlines())
    given = low | twelve
    cards = set.union(*(deck[h] for h in given))
    needed = set.union(*deck.values()) - cards
    high = sorted(set(hosts) - given)
    paths = DIRECTORY/'degree-ten-and-proper.g6'
    if construct:
        import numpy as np
        from scipy.optimize import Bounds, LinearConstraint, milp
        from scipy.sparse import lil_matrix
        matrix = lil_matrix((len(needed), len(high)))
        options = defaultdict(list)
        for i, h in enumerate(high):
            for g in deck[h] - cards:
                options[g].append(i)
        for row, g in enumerate(sorted(needed)):
            matrix[row, options[g]] = 1
        n = len(high)
        result = milp(np.ones(n), integrality=np.ones(n), bounds=Bounds(0, 1),
                      constraints=LinearConstraint(matrix.tocsr(), 1, np.inf),
                      options={"time_limit": 40})
        if result.x is None:
            raise ValueError(result.message)
        chosen = given | {h for h, x in zip(high, result.x) if x > 0.5}
        paths.write_text("\n".join(sorted(chosen))+"\n")
    chosen = set(paths.read_text().splitlines())
    assert given <= chosen <= set(hosts)
    assert set.union(*(deck[h] for h in chosen)) == set.union(*deck.values())
    print(len(low), "of degree at most ten;", len(chosen)-len(low), "other hosts;", len(chosen), "total")
    print(len(needed), "edge-deletion classes not initially covered")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--construct', action='store_true')
    main(parser.parse_args().construct)
