"""Exact dual-cone test for a realizable pass Z map. No parent list is used."""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

from flint import fmpz_mat

GROWTH = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(GROWTH.parent/'reductions'))
from propagation import variables, lifted_columns
from reduce_maps import edges, kind
from lengths import _positive


def negative(columns, protected, e):
    """Can e be negative in a signed solution strictly positive on protected?"""
    free = set(columns) - protected - {e}
    n = len(columns[e][0])
    a = fmpz_mat(2*len(free), n, [x for v in free for row in columns[v] for x in row])
    ker, dim = a.nullspace()
    if dim == 0:
        return True
    signed = [row for v in protected for row in columns[v]]
    signed += [[-x for x in row] for row in columns[e]]
    matrix = fmpz_mat(signed) * ker
    cols = {tuple(int(matrix[i,j]) for j in range(dim)) for i in range(len(signed))}
    return _positive(tuple(sorted(row for row in cols if any(row))))


def without_p(faces, c, traps):
    a = fmpz_mat(len(traps), len(set(c.values())))
    for i, (l,s,r) in enumerate(traps):
        a[i,l] += 1
        a[i,s] -= 1
        a[i,r] -= 1
    k, dim = a.nullspace()
    if dim == 1:
        return 'ray'
    if dim != 2:
        return 'reducible'
    # Each line x_i=0 meets the two-dimensional cone in at most a ray.
    for i in range(a.ncols()):
        vals = [k[j,0]*k[i,1] - k[j,1]*k[i,0] for j in range(a.ncols())]
        if min(vals) < 0 < max(vals):
            continue
        if sum(sum(vals[c[e]] != 0 for e in edges(v)) >= 3 for v,w in faces) >= 4:
            return 'reducible'
    return 'two flat rays'


def classify(faces):
    """The caller must supply a strictly realized map containing Z."""
    c, traps, pent = variables(faces)
    if not pent:
        return without_p(faces, c, traps)
    protected = {v for row in pent for v in row}
    classes = set(c.values())
    cols = lifted_columns(classes, traps, pent)
    # Long bases are positive sums. Following a summand strictly decreases length.
    sinks = classes - {l for l,s,a in traps}
    def generated(pins):
        return all(not negative(cols,pins,i) for i in sorted(sinks-pins))
    if generated(protected):
        return 'P cone'
    if len(pent) != 2:
        return 'reducible'
    # The least support containing P and closed under opposite-side transfers.
    strip = protected.copy()
    while True:
        size = len(strip)
        for l,s,a in traps:
            if l in strip or s in strip:
                strip.update((l,s))
        if size == len(strip):
            break
    if any(a in strip for l,s,a in traps):
        return 'reducible'
    for v,w in faces:
        if kind(w) in 'TRA' and all(c[e] in strip for e in edges(v)):
            return 'reducible'
    # The 0/1 strip indicator is now a flat solution. Add one transverse edge.
    g = min(classes-strip)
    if generated(protected | {g}):
        return 'flat pair'
    return 'reducible'


def audit(workers):
    """Compare only after classification. The old list is a control."""
    from concurrent.futures import ProcessPoolExecutor
    root = GROWTH.parents[3]/'output'
    path = root/'parquet-small-z-4455-search/pass-z-final/pass-z-catalogue.json.gz'
    with gzip.open(path, 'rt') as stream:
        data = json.load(stream)['types']
    with ProcessPoolExecutor(workers) as pool:
        verdicts = list(pool.map(classify, (r['faces'] for r in data.values()), chunksize=16))
    print(Counter(verdicts))
    records = root/'z-universal/strict/terminal-growth/benchmark/forest.jsonl'
    old = [json.loads(line) for line in records.read_text().splitlines()]
    got = {k for k,v in zip(data,verdicts) if v!='reducible'}
    expected = {r['id'] for r in old if 'parent' not in r}
    if len(data)!=len(old) or set(data)!={r['id'] for r in old} or got!=expected:
        raise ArithmeticError(('coverage mismatch', sorted(got ^ expected)))
    print('Agreement on all',len(data),'recorded maps.')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    audit(parser.parse_args().workers)
