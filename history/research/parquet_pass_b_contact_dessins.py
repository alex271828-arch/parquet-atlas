"""Audit clean dessins of the connected induced contact graphs on the icosahedron.

Black vertices are active pentagons. A white bivalent vertex subdivides each
contact edge. The cyclic orders come from the oriented icosahedron. The input
family records identify reflections; the audit keeps the two orientations
separate until it has compared their canonical monodromy permutations.
"""
from collections import Counter, defaultdict
from itertools import combinations

import networkx as nx
from sympy import Poly, symbols
from sympy.combinatorics import Permutation, PermutationGroup

from parquet_pass_b_connected_contacts import LABELS, cards, graph_key, host_graph


def cycle_lengths(perm):
    pending = set(range(len(perm)))
    lengths = []
    while pending:
        i = next(iter(pending))
        length = 0
        while i in pending:
            pending.remove(i)
            length += 1
            i = perm[i]
        lengths.append(length)
    return tuple(sorted(lengths))


def canonical_permutations(turn, flip):
    """Simultaneous relabelling, preserving orientation and the two colours."""
    def trace(root):
        darts = [root]
        labels = {root: 0}
        for dart in darts:
            for neighbour in (turn[dart], flip[dart]):
                if neighbour not in labels:
                    labels[neighbour] = len(darts)
                    darts.append(neighbour)
        assert len(darts) == len(turn)
        return tuple((labels[turn[d]], labels[flip[d]]) for d in darts)

    return min(trace(d) for d in range(len(turn)))


def induced_dessin(embedded, vertices):
    included = set(vertices)
    rotations = {v: [w for w in embedded.neighbors_cw_order(v) if w in included]
                 for v in vertices}
    darts = [(v, w) for v, around in rotations.items() for w in around]
    index = {d: i for i, d in enumerate(darts)}
    turn = [index[v, around[(i + 1) % len(around)]]
            for v, around in rotations.items() for i in range(len(around))]
    flip = [index[w, v] for v, w in darts]
    face = [turn[flip[d]] for d in range(len(darts))]
    passport = tuple(cycle_lengths(p) for p in (turn, flip, face))
    assert set(passport[1]) == {2}
    assert sum(map(len, passport)) - len(darts) == 2
    inverse = [0] * len(darts)
    for i, j in enumerate(turn):
        inverse[j] = i
    return passport, canonical_permutations(turn, flip), canonical_permutations(inverse, flip)


def audit():
    host = host_graph()
    graph = nx.Graph(host.get_edgelist())
    planar, embedded = nx.check_planarity(graph)
    assert planar and nx.node_connectivity(graph) == 5
    names = {graph_key(host.induced_subgraph(subset)): ''.join(LABELS[i] for i in subset)
             for _, subset, *_ in cards()}
    passports = defaultdict(set)
    dessins = defaultdict(set)
    drawings = Counter()
    for n in range(2, host.vcount() + 1):
        for vertices in combinations(range(host.vcount()), n):
            subgraph = host.induced_subgraph(vertices)
            if not subgraph.is_connected():
                continue
            name = names[graph_key(subgraph)]
            passport, code, mirror = induced_dessin(embedded, vertices)
            passports[name].add(passport)
            dessins[name].add((code, mirror))
            drawings[name] += 1
    assert len(passports) == 56
    assert all(len(p) == 1 for p in passports.values())
    assert len(set.union(*passports.values())) == 56
    chiral = []
    for name, members in dessins.items():
        oriented, mirror = sorted(members)[0]
        assert members == {(oriented, mirror), (mirror, oriented)}
        if oriented != mirror:
            chiral.append(name)
    assert len(chiral) == 7 and sum(map(len, dessins.values())) == 63
    return drawings, passports, dessins, sorted(chiral)


def verify_examples(passports, dessins):
    # Here t=z^5, with clean dessin black vertices over 0.
    t = symbols('t')
    cycle_num, cycle_den = -(t - 1)**2, 4*t
    wheel_num, wheel_den = t*(t + 8)**3, 64*(t - 1)**3
    assert Poly(cycle_num - cycle_den + (t + 1)**2, t).is_zero
    assert Poly(wheel_num - wheel_den - (t*t - 20*t - 8)**2, t).is_zero
    assert passports['NACab'] == {((2,)*5, (2,)*5, (5, 5))}
    assert passports['NABCDE'] == {((3,)*5 + (5,), (2,)*10, (3,)*5 + (5,))}
    for name, order in [('NACab', 10), ('NABCDE', 7500), ('NABCDEabcdeS', 60)]:
        (code, mirror), = dessins[name]
        turn, flip = zip(*code)
        assert PermutationGroup(Permutation(turn), Permutation(flip)).order() == order


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable verification assertions')
    drawings, passports, dessins, chiral = audit()
    verify_examples(passports, dessins)
    print(f'{sum(drawings.values())} embedded vertex subsets, {len(passports)} distinct passports, '
          f'{sum(map(len, dessins.values()))} oriented dessins.')
    print('Graph names splitting into complex-conjugate pairs:', ', '.join(chiral))
    print('Cycle, wheel and full host monodromy orders:', 10, 7500, 60)
