"""Counterexample search for six freely variable nonoverlapping vertex cuts of an icosahedron.

Each plane cuts the five incident unit edges at one common depth d_i in (0,1).
The other six depths vanish. Two cut planes may meet on their common old edge
but their removed triangular corners have disjoint interiors. In an old
triangle with k cuts and c contacts the residual polygon has 3+k-c sides.
Its corners are 60 or 120 degrees, so the PP test there is k-c <= 1.
The type depends only on the positive depths and contacting edge pairs.
No discretization of depths is used in the counterexample formula.
"""
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
from time import perf_counter
from zipfile import ZipFile
import gzip

import networkx as nx
import z3

from parquet_core_triangulation_icosahedron import GRAPH, VERTICES, TRIANGLES, EDGES, EDGE_NUMBER, develop
from parquet_rim10_search_topology import map_code
from parquet_sixty_trivalent_sweep import fingerprint

ROOT = Path(__file__).resolve().parents[1]


def signature(d):
    return (tuple(i for i in VERTICES if d[i] > 0),
            tuple(j for j,(a,b) in enumerate(EDGES) if d[a]+d[b] == 6))


def image(signature, action):
    cut, contacts = signature
    return (tuple(sorted(action[i] for i in cut)),
            tuple(sorted(EDGE_NUMBER[tuple(sorted((action[a],action[b])))]
                         for j in contacts for a,b in [EDGES[j]])))


def angular_type(d):
    faces=develop(d)
    if faces is None:
        raise ValueError("invalid facet shapes")
    return fingerprint(map_code(faces,seed=None))


def run():
    with ZipFile(ROOT/'output/pdf/parquet-five-face-seeds/seed-checks.zip') as archive:
        with gzip.GzipFile(fileobj=archive.open('ports/pentagons.jsonl.gz')) as stream:
            catalogue = {r['id'] for r in map(json.loads,stream)
                         if sum(len(f)==5 for f,_ in r['faces'])==6}
    library = json.loads((ROOT/'output/parquet-core-seed-search/icosahedral-cuts.json').read_text())
    group = list(nx.isomorphism.GraphMatcher(GRAPH,GRAPH).isomorphisms_iter())
    # Only the set of positive sites is symmetry-reduced. Every contact
    # pattern remains a candidate on its representative six-element set.
    cuts = set(combinations(VERTICES,6))
    representatives = set()
    while cuts:
        orbit = {image((next(iter(cuts)),()),a)[0] for a in group}
        representatives.add(min(orbit))
        cuts -= orbit
    patterns = {}
    for row in library['types']:
        if row['pentagons'] != 6:
            continue
        depths = row['setbacks_in_sixths']
        uid = angular_type(depths)
        assert uid == row['id'] and uid in catalogue
        s = signature(depths)
        for a in group:
            pattern = image(s,a)
            if pattern[0] in representatives:
                assert pattern not in patterns or patterns[pattern] == uid
                patterns[pattern] = uid
    solver = z3.SolverFor('QF_LRA')
    d = [z3.Real(f'd{i}') for i in VERTICES]
    positive = [x>0 for x in d]
    contacts = [d[i]+d[j]==1 for i,j in EDGES]
    solver.add(*(z3.And(x>=0,x<1) for x in d))
    solver.add(*(d[i]+d[j]<=1 for i,j in EDGES))
    def selection(S):
        return z3.And(*(p if i in S else z3.Not(p) for i,p in enumerate(positive)))
    solver.add(z3.Or(*(selection(S) for S in sorted(representatives))))
    for triangle in TRIANGLES:
        solver.add(z3.Sum(*(z3.If(positive[i],1,0) for i in triangle)) <=
                   1+z3.Sum(*(z3.If(contacts[EDGE_NUMBER[e]],1,0) for e in combinations(triangle,2))))
    ids = sorted(set(patterns.values()))
    enables = {uid:z3.Bool('exclude_'+uid) for uid in ids}
    for (S,E),uid in sorted(patterns.items()):
        inner = [j for j,(a,b) in enumerate(EDGES) if a in S and b in S]
        exact = z3.And(selection(S),*[contacts[j] if j in E else z3.Not(contacts[j]) for j in inner])
        solver.add(z3.Implies(enables[uid],z3.Not(exact)))
    begin=perf_counter()
    full=solver.check(*enables.values())
    elapsed=perf_counter()-begin
    assert full==z3.unsat, full
    begin=perf_counter()
    for uid in ids:
        assert solver.check(*(bit if k!=uid else z3.Not(bit) for k,bit in enables.items()))==z3.sat
        model=solver.model()
        witness=[6*Fraction(model.eval(x).numerator_as_long(),model.eval(x).denominator_as_long()) for x in d]
        assert angular_type(witness)==uid
    return dict(archived_six_pentagon_types=len(catalogue),placement_orbits=len(representatives),
                blocked_signatures=len(patterns),blocked_angular_types=len(ids),
                full_query=str(full), full_query_seconds=round(elapsed,3),
                leave_one_out_recovered=len(ids), leave_one_out_seconds=round(perf_counter()-begin,3))


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
