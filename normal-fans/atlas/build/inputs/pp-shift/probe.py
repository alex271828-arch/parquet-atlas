"""Common access to the original project basis and corner-labelled spherical maps."""

import sys, gzip, json, csv
from pathlib import Path
from collections import Counter, defaultdict
from functools import reduce
from operator import or_

P = Path(__file__).resolve().parent
D = P.parent / "pp-core-derivation"
sys.path.insert(0, str(D))
from algebra import Host, bit_indices, canon
from tiles import rings, hosts
from fixed import actions

F = (
    hosts()
    | json.load(gzip.open(P.parent / "pp-assembly/catalogue.json.gz"))["supplement"]
)
M = {h: Host(b) for h, b in F.items()}
B = json.load(gzip.open(D / "basis.json.gz"))
T = list(csv.DictReader(open(P.parent / "pp-assembly/blocks.csv")))


def union(z):
    return reduce(or_, z, 0)


def mask(z):
    return sum(1 << i for i in set(z))


def word(w):
    return min(z[i:] + z[:i] for z in (w, w[::-1]) for i in range(len(w)))


def chamber(H):
    H.f = list(rings([H.n[x] for x in H.o]))
    H.cell = {d: j for j, g in enumerate(H.f) for d in g}
    H.word = [word(tuple(H.k[i] for i in g)) for g in H.f]
    return H
