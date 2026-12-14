"""Derive the finite set tests for parquet_rotunda_burnside.py from scratch.

Run python3.10 research/parquet_rotunda_cuts.py to check the published pairs
or add --write to regenerate the file. No catalogue or stored metric is used.
At each unstarred rim position we allow two auxiliary trapezoids, one per
side. At most one may have positive leg length. A zero leg collapses the
trapezoid to the old common edge. At a starred position the sole trapezoid
belongs to the base and becomes a triangle on restoration.

The expanded face equations are A x + B y = 0. The old lengths x include
the ordinary edges created by restoration. The variables y are the surviving
opening lengths and the auxiliary leg lengths. We certify A x0 = 0 for
x0 strictly positive in every base. Thus every projected solution y lifts:
add enough of x0 to any lift x. The remaining condition is that the support
of y meet both signs or neither in each elementary row of the projection.
"""

import argparse
from collections import Counter
from functools import cache
from itertools import product
import json

from flint import ctx

from parquet_pass_b_birotunda_cores import rotunda, whole_belt
from parquet_rim10_realization import REAL, echelon, intrinsic_steps
from parquet_rotunda_burnside import CUTS, KINDS, LABELS, bases, contacts
from parquet_sixty_q27_variable_j25_openings import blocks


steps = cache(intrinsic_steps)


def edge(a, b):
    return tuple(sorted((a, b)))


def template(kind, R):
    if kind != 'seam':
        if kind == 'antiprism':
            return whole_belt(kind, 0), {}
        return whole_belt(kind[:-1], int(kind[-1])), {}
    rim = list(range(10))
    caps, band, legs = [], [], {}
    for side in range(2):
        moved = {}
        for i in range(5):
            label = 20+5*side+i
            if 20+5*(1-side)+i in R:
                continue
            a, b = 2*i, 2*i+1
            for v in (a, b):
                moved[v] = v+10*(side+1)
                if label not in R:
                    legs[edge(v, moved[v])] = label
            band.append(((a, b, moved[b], moved[a]), (3, 3, 6, 6)))
        caps.extend(rotunda(side, rim, moved))
    return caps+band, legs


def system(kind, R):
    faces, legs = template(kind, R)
    deleted = {16*(v-30) if v >= 30 else 16*((v-20)//5) + 3*(v%5) + 2 for v in R}
    # Restoring a pentagon sets its five perimeter lengths to zero in
    # the fully opened template. Two 120-degree corners then give one 60.
    zero = set()
    for i in deleted:
        ring, word = faces[i]
        assert word == (5,)*5
        zero.update(edge(a,b) for a,b in zip(ring, ring[1:]+ring[:1]))
    assert zero.isdisjoint(legs)
    labels = sorted(set(contacts(R)) | set(legs.values()))
    variables = [(100+v,) if v < 20 else (200+v,) for v in labels]

    rows = []
    for i, (ring, word) in enumerate(faces):
        if i in deleted:
            continue
        boundary, angles = [], []
        for a,b,k in zip(ring, ring[1:]+ring[:1], word):
            if a >= 100 and k == 3:
                boundary.append((a,))
                angles.append(6)
                k = 6
            e = edge(a, b)
            boundary.append((200+legs[e],) if e in legs else e)
            angles.append(k)
        for coeffs in zip(*steps(tuple(angles))):
            row = {}
            for e,c in zip(boundary, coeffs):
                if e not in zero:
                    row[e] = row.get(e, 0)+c
            rows.append({e:c for e,c in row.items() if c != 0})
    columns = set().union(*rows)
    assert columns.issuperset(variables)
    old = sorted(columns.difference(variables))
    index = {e:i for i,e in enumerate(old+variables)}
    return len(old), labels, [{index[e]:c for e,c in row.items()} for row in rows]


def certify_base(n, rows):
    """One of the 1,2 assignments to the free old lengths always works."""
    old = [{j:c for j,c in row.items() if j < n} for row in rows]
    pivots = echelon(old)
    free = sorted(set(range(n)) - set(pivots))
    order = sorted(pivots, reverse=True)
    assert len(free) <= 7
    x = [None]*n
    for trial in product((REAL(1), REAL(2)), repeat=len(free)):
        for j,v in zip(free, trial):
            x[j] = v
        for j in order:
            x[j] = -sum(c*x[k] for k,c in pivots[j].items())
        if all(REAL.gt(v, 0) for v in x):
            assert all(sum(c*x[j] for j,c in row.items()) == 0 for row in old)
            return
    raise ArithmeticError('No positive base certificate')


def cuts(kind, R):
    n, labels, rows = system(kind, R)
    certify_base(n, rows)
    pivots = echelon(rows)
    relations = [[REAL(1) if i == j else tail.get(j, REAL(0)) for j in range(n, n+len(labels))]
                 for i,tail in sorted(pivots.items()) if i >= n]

    def letters(mask):
        return ''.join(LABELS[v] for i,v in enumerate(labels) if mask & (1 << i))

    return sorted(sorted([letters(a), letters(b)]) for part in blocks(relations)
                  for a,b in part['separators'])


def generate():
    with ctx.workprec(192):
        return {key:cuts(kind, R) for kind in KINDS for key,R,_ in bases(kind)}


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    data = generate()
    if args.write:
        lines = [f'  {json.dumps(k)}: {json.dumps(v)}' for k,v in data.items()]
        CUTS.write_text('{\n' + ',\n'.join(lines) + '\n}\n')
    assert json.loads(CUTS.read_text()) == data
    print('Verified bases by number of signed pairs', dict(sorted(Counter(map(len, data.values())).items())))
