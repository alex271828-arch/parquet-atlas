"""Test whether a pass-five body has *any* 3D trapezoid-free normal coarsening.

Start with the maps for which the earlier search found no parquet parent.
A reduced pentagon may now have a 36-degree corner. We solve over Q(sqrt(5))
with exact rational SMT, and check positive certificates with integer arithmetic.

Here t=2*cos(2*pi/5). On a fixed support the equations are over Q(t); by
density any real positive solution admits a nearby solution in Q(t) on that
support. If x=u+v*t>0, multiplying by (1+t)^(2k) suppresses the conjugate
relative to x. For large k the two rational coefficients of every positive
length therefore become positive simultaneously. A final rational scaling
makes all those coefficients at least one. This gives an exact rational
formulation of positivity despite the non-coordinatewise ordering on Q(t).
"""
from collections import Counter
from fractions import Fraction
from multiprocessing import Pool
import gzip
import json

import z3
from parquet_c5_z_rigidity import (
    OUTPUT, edge_cycles, equations, is_z, length_classes, long_base, rational_matrix
)


def has_area(bits, word):
    if is_z(word):
        return bits[(long_base(word) + 1) % 4]
    if len(word) == 4:
        return bits[0] and bits[1]
    return any(bits)


def verify(cycles, indices, rows, witness):
    lengths = [(Fraction(a), Fraction(b)) for a, b in witness]
    flags = [a + b > 0 for a, b in lengths]
    assert all((a == b == 0) or (a > 0 and b > 0) for a, b in lengths)
    for row in rows:
        rational, irrational = 0, 0
        for j, a, b in row:
            u, v = lengths[j]
            rational += a * u + b * v
            irrational += b * u + (a - b) * v
        assert (rational, irrational) == (0, 0)
    areas = 0
    cropped = False
    for cycle, word in cycles:
        bits = [flags[indices[i]] for i in cycle]
        areas += has_area(bits, word)
        if is_z(word):
            i = long_base(word)
            assert not (bits[(i + 1) % 4] and bits[(i + 2) % 4])
        if len(word) == 5 and sum(bits) in (3, 4):
            cropped = True
    assert areas >= 3 and cropped


def solve(item):
    edges, cycles = edge_cycles(item["faces"])
    indices = length_classes(cycles, len(edges))
    count = len(set(indices))
    rows, _ = equations(cycles, indices)
    s = z3.SolverFor("QF_LRA")
    uv = [z3.Real(f"q{i}") for i in range(2 * count)]
    on = [z3.Bool(f"p{i}") for i in range(count)]

    for j, present in enumerate(on):
        u, v = uv[2*j : 2*j + 2]
        s.add(z3.If(present, z3.And(u >= 1, v >= 1), z3.And(u == 0, v == 0)))
    for row in rational_matrix(rows, count).tolist():
        terms = [int(coefficient) * x for coefficient, x in zip(row, uv) if coefficient]
        if terms:
            s.add(z3.Sum(terms) == 0)

    area = []
    for cycle, word in cycles:
        bits = [on[indices[e]] for e in cycle]
        if is_z(word):
            i = long_base(word)
            leg, short = bits[(i + 1) % 4], bits[(i + 2) % 4]
            s.add(z3.Not(z3.And(leg, short)))
            area.append(leg)
        elif len(word) == 4:
            area.append(z3.And(bits[0], bits[1]))
        else:
            # A nonzero nonnegative closed triangle or pentagon has positive
            # area, since its edge directions include no opposite pair.
            area.append(z3.Or(*bits))
    # A 2D polytope has only two opposite normals with a 2D exposed face.
    s.add(z3.AtLeast(*area, 3))
    status = s.check()
    if status == z3.unsat:
        return item["id"], None
    if status != z3.sat:
        raise RuntimeError(f"{item['id']}: {status}")
    model = s.model()
    witness = [[str(model.eval(uv[2*j])), str(model.eval(uv[2*j+1]))] for j in range(count)]
    verify(cycles, indices, rows, witness)
    return item["id"], witness


def main():
    with gzip.open(OUTPUT / "parquet-c5-z-binary-parents.json.gz", "rt") as source:
        strict = json.load(source)["models"]
    failures = {k for k, v in strict.items() if v["status"] == "no full-dimensional Z-free parent"}
    with gzip.open(OUTPUT / "parquet-pass-5-maps.jsonl.gz", "rt") as source:
        models = [item for item in map(json.loads, source) if item["id"] in failures]
    with Pool(8) as workers:
        data = dict(workers.imap_unordered(solve, models))
    assert set(data) == failures
    counts = Counter("no parent" if witness is None else "parent with 36-degree face"
                     for witness in data.values())
    result = dict(counts=counts, lengths_in_first_occurrence_class_order=data)
    with gzip.open(OUTPUT / "parquet-c5-z-wide-parents.json.gz", "wt") as stream:
        json.dump(result, stream, sort_keys=True, separators=(",", ":"))
    print(dict(counts))


if __name__ == "__main__":
    main()
