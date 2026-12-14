"""Derive an opening test and the orbit polynomial for each midpoint cut.

Run with Python 3.10+, networkx and sympy. No census data are read.
Use --json PATH to save the complete register. Vertex labels are hexadecimal.
Throughout, a polynomial in the number of openings is evaluated at Q=2**40.
Each final coefficient counts at most 2**30 labelled patterns per core, so
the digits in base Q recover the exact coefficients without carries.
"""
import argparse
from collections import Counter
from functools import cache
from itertools import combinations
import json
from math import prod
from pathlib import Path

import networkx as nx
from sympy import QQ, sqrt


K = QQ.algebraic_field(sqrt(5))
phi = K.from_sympy((1 + sqrt(5)) / 2)
Q = 1 << 40
V = tuple(range(12))
label = '0123456789AB'


def word(vertices):
    return ''.join(label[i] for i in sorted(vertices))


def ico():
    # Twice the vertex coordinates for a unit-edge icosahedron.
    points = []
    for a in (1,-1):
        for b in (1,-1):
            v = (K.zero, K.one*a, phi*b)
            points.extend(v[j:]+v[:j] for j in range(3))
    graph = nx.Graph()
    graph.add_nodes_from(V)
    graph.add_edges_from((i,j) for i,j in combinations(V,2) if
                         sum(a*b for a,b in zip(points[i],points[j])) == phi)
    planar, embedding = nx.check_planarity(graph)
    assert planar and graph.number_of_edges()==30
    ring = [list(embedding.neighbors_cw_order(i)) for i in V]
    assert all(len(row)==5 for row in ring)
    return graph, ring


G, RING = ico()
E = sorted(G.edges())
F = [t for t in combinations(V,3) if all(G.has_edge(*e) for e in combinations(t,2))]
GROUP = [tuple(g[i] for i in V) for g in nx.isomorphism.GraphMatcher(G,G).isomorphisms_iter()]
assert len(F)==20 and len(GROUP)==120


def projected_rows(S, edges):
    """Eliminate b_0,...,b_19, a_0,...,a_11 over Q(sqrt(5)), keeping z."""
    pivots = {}

    def insert(row):
        while row:
            i = min(row)
            factor = row.pop(i)
            if i not in pivots:
                pivots[i] = {j:x/factor for j,x in row.items()}
                return
            for j,x in pivots[i].items():
                y = row.get(j,K.zero) - factor*x
                if y:
                    row[j] = y
                else:
                    row.pop(j,None)

    for u in set(V)-S:
        r = RING[u]
        fs = [F.index(tuple(sorted((u,r[i-1],r[i])))) for i in range(5)]
        # Cyclic supports are in span(1, cos(2 pi i/5), sin(2 pi i/5)).
        for j in (0,1):
            insert(dict(zip(fs[j:j+4],(-K.one,phi,-phi,K.one))))
    for j,(u,v) in enumerate(edges):
        f,g = (i for i,t in enumerate(F) if u in t and v in t)
        insert({20+u:K.one,20+v:K.one,f:-K.one,g:-K.one,32+j:-K.one})
    return [{j-32:x for j,x in {i:K.one,**row}.items()}
            for i,row in pivots.items() if i>=32]


def arc(u,v):
    """Opposite side of the oriented link of u, projected to antipodal axes."""
    ring = RING[u]
    i = ring.index(v)
    return tuple(min(k,next(iter(nx.descendants_at_distance(G,k,3))))
                 for k in (ring[(i+2)%5],ring[(i+3)%5]))


ARCS = [arc(*e) for e in E]
assert all(arc(v,u)==a for (u,v),a in zip(E,ARCS))
assert set(ARCS)=={(i,j) for i in range(6) for j in range(6) if i!=j}
for cell in [(i,) for i in V]+F:
    arcs = [a for e,a in zip(E,ARCS) if set(e)<=set(cell) or set(cell)<=set(e)]
    assert sorted(a for a,b in arcs)==sorted(b for a,b in arcs)


def cycles(g, edges):
    left = set(range(len(edges)))
    while left:
        orbit = set()
        i = min(left)
        while i not in orbit:
            orbit.add(i)
            left.remove(i)
            i = edges.index(tuple(sorted(g[u] for u in edges[i])))
        yield orbit


def product_on(orbits):
    return prod(1 + Q**len(c) for c in orbits)


def partitions(n):
    if n==0:
        yield ()
        return
    for p in partitions(n-1):
        for i,a in enumerate(p):
            yield p[:i]+(a+1,)+p[i+1:]
        yield p+(1,)


@cache
def acyclic(sizes):
    """Weighted acyclic condensations by inclusion-exclusion on sinks."""
    if not sizes:
        return 1
    answer = 0
    for mask in range(1,1<<len(sizes)):
        rest = tuple(a for i,a in enumerate(sizes) if not (mask>>i)&1)
        places = sum(rest)*(sum(sizes)-sum(rest))
        answer += (-1)**(mask.bit_count()+1)*(1+Q)**places*acyclic(rest)
    return answer


@cache
def strong(n):
    return (1+Q)**(n*(n-1)) - sum(prod(strong(a) for a in p)*acyclic(p)
                                   for p in partitions(n) if len(p)>1)


@cache
def full_fixed(orbits):
    if len(orbits)==30:
        # Each component is strongly connected, with no arcs between blocks.
        return sum(prod(strong(a) for a in p) for p in partitions(6))
    patterns = [0]
    for c in orbits:
        bits = sum(1<<i for i in c)
        patterns += [p|bits for p in patterns]
    answer = 0
    for mask in patterns:
        reach = [1<<i for i in range(6)]
        bits = mask
        while bits:
            i,j = ARCS[(bits & -bits).bit_length()-1]
            reach[i] |= 1<<j
            bits &= bits-1
        for j in range(6):
            for i in range(6):
                if reach[i] & (1<<j):
                    reach[i] |= reach[j]
        if all(reach[i]==reach[j] for i,j in combinations(range(6),2)
               if reach[i] & (1<<j) or reach[j] & (1<<i)):
            answer += Q**mask.bit_count()
    return answer


def full_poly():
    # One fixed polynomial per conjugacy class, including reflections.
    def compose(g,h):
        return tuple(g[i] for i in h)
    remaining = set(GROUP)
    total = 0
    while remaining:
        g = min(remaining)
        cls = {compose(compose(h,g),tuple(h.index(i) for i in V)) for h in GROUP}
        assert cls<=remaining
        remaining -= cls
        total += len(cls)*full_fixed(tuple(tuple(sorted(c)) for c in cycles(g,E)))
    return total


def register():
    visited = set()
    for mask in range(4096):
        if mask in visited:
            continue
        S = {i for i in V if mask>>i&1}
        images = [sum(1<<g[i] for i in S) for g in GROUP]
        visited.update(images)
        H = [g for g,m in zip(GROUP,images) if m==mask]
        assert min(images)==mask and len(H)*len(set(images))==120
        edges = [e for e in E if set(e)<=S]
        rows = projected_rows(S,edges)
        rec = dict(cut=word(S), contacts=list(map(word,edges)), stabilizer=len(H))
        if len(S)==12:
            assert len(rows)==5
            rec.update(rule='cycles', arcs=dict(zip(rec['contacts'],ARCS)))
            total = full_poly()
        else:
            assert len(rows)<=1
            pos,neg = set(),set()
            if rows:
                for i,x in rows[0].items():
                    s = K.to_sympy(x).is_positive
                    assert s is not None
                    (pos if s else neg).add(i)
                assert pos and neg
                rec.update(rule='balance',P=[word(edges[i]) for i in sorted(pos)],
                           N=[word(edges[i]) for i in sorted(neg)])
            else:
                rec.update(rule='free')
            total = 0
            for g in H:
                C = list(cycles(g,edges))
                total += product_on(C)
                if rows:
                    miss = lambda A: product_on(c for c in C if c.isdisjoint(A))
                    total -= miss(pos)+miss(neg)-2*miss(pos|neg)
        poly,remainder = divmod(total,len(H))
        assert not remainder
        counts = [poly//(Q**i)%Q for i in range(len(edges)+1)]
        assert counts[0]==counts[-1]==1 and poly<Q**len(counts)
        yield dict(**rec,by_openings=counts,types=sum(counts))
    assert len(visited)==4096


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',type=Path)
    args = parser.parse_args()
    cases = list(register())
    print('Cuts  Free  Balance  Cycles       Types')
    for k in range(13):
        rows = [r for r in cases if len(r['cut'])==k]
        n = Counter(r['rule'] for r in rows)
        print(f"{k:4} {n['free']:5} {n['balance']:8} {n['cycles']:7} {sum(r['types'] for r in rows):11,}")
    for key in ['free','balance','cycles']:
        rows = [r for r in cases if r['rule']==key]
        print(key,len(rows),sum(r['types'] for r in rows))
    print('Total',sum(r['types'] for r in cases))
    if args.json:
        data = dict(labels=label, edges=list(map(word,E)), faces=list(map(word,F)),
                    group=[''.join(label[j] for j in g) for g in sorted(GROUP)],
                    cores=cases)
        args.json.write_text(json.dumps(data,indent=2)+'\n')
