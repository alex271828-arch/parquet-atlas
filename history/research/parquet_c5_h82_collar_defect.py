"""Test fixed typed H82 two-layer disks against the 720-degree curvature budget.

Use only the angle multiset on the boundary. Distinct boundary vertices may
be identified in any groups; even topologically impossible groups are allowed
in this lower bound. Extra sectors may have any angle in the pass-5 budget.
Each supplied face of a tested disk is retained as a distinct face.
"""

from collections import Counter, defaultdict
import csv
from functools import lru_cache
import gzip
import json
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / 'output'
ANGLE = {3: 60, 4: 90, 5: 108, 6: 120}
IMPOSSIBLE = float('inf')


@lru_cache(None)
def star_defect(count, total, largest):
    if total >= 360 or count > 5:
        return IMPOSSIBLE
    cost = 360 - total if count >= 3 and 2 * largest < total else IMPOSSIBLE
    if count < 5:
        for a in ANGLE.values():
            cost = min(cost, star_defect(count+1, total+a, max(largest, a)))
    return cost


def rim_defect(fans):
    kinds = sorted(set(fans))
    frequency = Counter(fans)
    initial = tuple(frequency[k] for k in kinds)
    groups = []

    # Group multiplicities, followed by the cheapest possible completed link.
    def enumerate_groups(i, counts, degree, total, largest):
        if total >= 360 or degree > 5:
            return
        if i == len(kinds):
            if degree:
                cost = star_defect(degree, total, largest)
                if cost != IMPOSSIBLE:
                    groups.append((tuple(counts), cost))
            return
        fan = kinds[i]
        for n in range(min(initial[i], (5-degree)//len(fan))+1):
            enumerate_groups(i+1, counts+[n], degree+n*len(fan), total+n*sum(fan),
                             max(largest, max(fan)) if n else largest)

    enumerate_groups(0, [], 0, 0, 0)

    @lru_cache(None)
    def minimum(left):
        if not any(left):
            return 0
        first = next(i for i,n in enumerate(left) if n)
        best = IMPOSSIBLE
        for take, cost in groups:
            if take[first] and all(a <= b for a,b in zip(take, left)):
                rest = tuple(b-a for a,b in zip(take, left))
                best = min(best, cost+minimum(rest))
        return best

    return minimum(initial)


def bound(faces):
    edges = Counter()
    sectors = defaultdict(list)
    for vs,ws in faces:
        for a,b,w in zip(vs, vs[1:]+vs[:1], ws):
            edges[tuple(sorted((a,b)))] += 1
            sectors[a].append(ANGLE[w])
    assert all(k in (1,2) for k in edges.values())
    rim = {v for e,k in edges.items() if k == 1 for v in e}
    sealed = sum(360-sum(fan) for v,fan in sectors.items() if v not in rim)
    if sealed > 720:
        return sealed, None
    return sealed, rim_defect([tuple(sorted(sectors[v])) for v in rim])


def snub_control():
    path = OUT/'parquet-pass-5-maps.jsonl.gz'
    with gzip.open(path, 'rt') as data:
        for line in data:
            body = json.loads(line)
            marks = [i for i,b in body['pentagon_marks'] if b == 'H82']
            if marks and len(body['faces']) == 92:
                break
        else:
            raise ValueError('snub dodecahedron missing')
    faces = body['faces']
    included = {marks[0]}
    for _ in range(2):
        vertices = {v for i in included for v in faces[i][0]}
        included = {i for i,(vs,_) in enumerate(faces) if vertices.intersection(vs)}
    assert len(included) == 31
    costs = bound([faces[i] for i in sorted(included)])
    assert sum(costs) <= 720 and bound(faces) == (720, 0)
    return costs


def main():
    with (OUT/'parquet-c5-h82-second-layer.csv').open() as data:
        keep = {r['cyclic_triples'] for r in csv.DictReader(data)
                if r['common_face_words_on_rim'] == '1'}
    results = Counter()
    complete = []
    with gzip.open(OUT/'parquet-c5-h82-outer-collars.jsonl.gz', 'rt') as data:
        for line in data:
            rec = json.loads(line)
            if rec['shape'] not in keep:
                continue
            keep.remove(rec['shape'])
            interior, rim = bound(rec['faces'])
            if rim is None:
                results['sealed_defect_above_720'] += 1
            else:
                total = interior + rim
                results['with_rim_above_720' if total > 720 else 'within_budget'] += 1
                complete.append((total, interior, rim, rec['shape']))
    assert not keep and sum(results.values()) == 348
    print(dict(results))
    for total, interior, rim, shape in sorted(complete):
        print(f'{total} = {interior} + {rim}    {shape}')
    print('snub control, interior and minimum boundary charge:', snub_control())


if __name__ == '__main__':
    main()
