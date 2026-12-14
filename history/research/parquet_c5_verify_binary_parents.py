"""Independently check every catalogue decision with one Z3 Boolean per edge.

Run python3.10 research/parquet_c5_verify_binary_parents.py from the project.
"""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import gzip
import json

import z3

from parquet_c5_witnesses import OUT


def face_edges(vertices):
    return [tuple(sorted((u, v))) for u, v in zip(vertices, vertices[1:] + vertices[:1])]


def verify(case):
    model, claimed = case
    edges = {e for vertices, _ in model['faces'] for e in face_edges(vertices)}
    bits = {e: z3.Bool('e%d_%d' % e) for e in edges}
    solver = z3.Solver()
    area_faces, pentagons = [], []
    for ring, word in model['faces']:
        values = [bits[e] for e in face_edges(ring)]
        if len(word) in (3, 5):
            solver.add([v == values[0] for v in values[1:]])
            area_faces.append(values[0])
            if len(word) == 5:
                pentagons.append(values[0])
        elif word[0] == word[2]:
            solver.add(values[0] == values[2], values[1] == values[3])
            area_faces.append(z3.And(values[0], values[1]))
        else:
            by_endpoints = {}
            for i, value in enumerate(values):
                pair = tuple(sorted((word[i], word[(i+1) % 4])))
                by_endpoints.setdefault(pair, []).append(value)
            long, = by_endpoints[3, 3]
            short, = by_endpoints[6, 6]
            leg, other = by_endpoints[3, 6]
            solver.add(leg == other, long == z3.Or(short, leg),
                       z3.Not(z3.And(short, leg)))
            area_faces.append(leg)
    solver.add(z3.PbGe([(a, 1) for a in area_faces], 3))
    if claimed == 'pentagonal parent':
        solver.add(z3.Or(pentagons))
        assert solver.check() == z3.sat, model['id']
    elif claimed == 'parent without a pentagon':
        assert solver.check() == z3.sat, model['id']
        solver.add(z3.Or(pentagons))
        assert solver.check() == z3.unsat, model['id']
    else:
        assert claimed == 'no full-dimensional Z-free parent'
        assert solver.check() == z3.unsat, model['id']
    return claimed


def run():
    with gzip.open(OUT / 'parquet-c5-z-binary-parents.json.gz', 'rt') as src:
        catalogue = json.load(src)
    results = catalogue['models']
    with gzip.open(OUT / 'parquet-pass-5-maps.jsonl.gz', 'rt') as src:
        cases = [(m, results[m['id']]['status']) for m in map(json.loads, src)
                 if m['id'] in results]
    with ProcessPoolExecutor(max_workers=4) as pool:
        counts = Counter(pool.map(verify, cases, chunksize=12))
    assert counts == catalogue['counts']
    print(dict(counts))


if __name__ == '__main__':
    run()
