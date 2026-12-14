"""Replay the exact two-parameter deformation of the 12-face pass-5 example.

Run with python3.10 research/parquet_c5_golden_antiprism.py from the project.
The equations use only the directed face angles, so they apply to every
realization with the catalogue map. Lengths in the interior are positive.
Their integrals along oriented edges give a convex body in any original
normal fan. At the boundary, zero edges are contracted.
"""
from collections import Counter
import gzip
import json

import sympy as sp

from parquet_c5_z_binary_parents import Classes, keys
from parquet_c5_witnesses import OUT
from parquet_z_3344_paired_anchors import save


MODEL = 'd024fe720421d3c8454af6652ffcb92a1a0b5b19273abacd7b6313ae06540b9a'
PHI = (1 + sp.sqrt(5)) / 2


def face_edges(vertices):
    return [keys(u, v) for u, v in zip(vertices, vertices[1:] + vertices[:1])]


def exact_lengths(faces):
    classes = Classes()
    equations = []
    z_pairs = []
    for vertices, angles in faces:
        edges = face_edges(vertices)
        for edge in edges:
            classes.find(edge)
        if len(angles) == 3:
            for edge in edges[1:]:
                classes.join(edges[0], edge)
        elif len(angles) == 5:
            # Expand (1, z, z², z³, z⁴) in the real basis (1, z),
            # z=exp(2*pi*i/5), z²=(phi-1)z-1.
            t = PHI - 1
            equations.append(list(zip(edges, [1, 0, -1, -t, t])))
            equations.append(list(zip(edges, [0, 1, t, -t, -1])))
        else:
            j, = [i for i in range(4) if angles[i] == angles[(i + 1) % 4] == 3]
            long, leg, short, other_leg = edges[j:] + edges[:j]
            classes.join(leg, other_leg)
            equations.append([(long, 1), (short, -1), (leg, -1)])
            z_pairs.append((short, leg))

    edge_classes = sorted({classes.find(e) for e in classes.parent})
    variables = dict(zip(edge_classes, sp.symbols(f'v:{len(edge_classes)}')))
    def var(edge):
        return variables[classes.find(edge)]

    a, b = sp.symbols('a b', real=True)
    (first_short, first_leg), (second_short, second_leg) = z_pairs
    assert var(first_short) == var(second_short)
    system = [sum(c * var(e) for e, c in eq) for eq in equations]
    system.extend((var(first_short) - a, var(second_leg) - b))
    solution, = sp.linsolve(system, *variables.values())
    assert all(expr.free_symbols <= {a, b} for expr in solution)
    substitution = dict(zip(variables.values(), solution))
    assert sp.simplify(substitution[var(first_leg)] - (a / PHI**2 + PHI * b)) == 0
    result = {e: sp.expand(substitution[var(e)]) for e in sorted(classes.parent)}
    for length in result.values():
        coefficients = [sp.simplify(length.coeff(v)) for v in (a, b)]
        assert all(c.is_nonnegative for c in coefficients)
        assert any(c.is_positive for c in coefficients)
    return a, b, result


def contracted_facets(faces, lengths, endpoint):
    values = {e: sp.simplify(x.subs(endpoint)) for e, x in lengths.items()}
    clusters = Classes()
    for e, length in values.items():
        if length == 0:
            clusters.join(*e)
    facets = []
    for vertices, angles in faces:
        cycle = list(dict.fromkeys(clusters.find(v) for v in vertices))
        if len(cycle) < 3:
            continue
        sides = [values[e] for e in face_edges(vertices) if values[e] != 0]
        facets.append(dict(vertices=cycle, source_word=angles, sides=list(map(str,sides))))
    return facets


def run():
    with gzip.open(OUT / 'parquet-pass-5-maps.jsonl.gz', 'rt') as src:
        model = next(m for m in map(json.loads, src) if m['id'] == MODEL)
    a, b, lengths = exact_lengths(model['faces'])
    core = contracted_facets(model['faces'], lengths, {a: 0, b: 1})
    kinds = Counter(tuple(sorted(f['sides'])) for f in core)
    unit, golden = '1', str(sp.expand(PHI))
    assert kinds == Counter({
        (unit, unit, unit): 4, (golden, golden, golden): 1,
        tuple(sorted((unit, unit, golden))): 3})
    incidence = Counter(e for f in core for e in face_edges(f['vertices']))
    assert set(incidence.values()) == {2} and len(incidence) == 12
    upper = next(f['vertices'] for f in core if set(f['sides']) == {golden})
    lower, = [f['vertices'] for f in core if set(f['vertices']).isdisjoint(upper)]
    assert len(set(upper + lower)) == 6
    # Equilateral bases of circumradii 1/sqrt(3) and phi/sqrt(3) are
    # offset by 60 degrees; all lateral edges have length 1.
    height_squared = sp.simplify(1 - (1 + PHI**2 - PHI)/3)
    assert height_squared == sp.Rational(1, 3)
    h = sp.sqrt(height_squared)
    coordinates = {}
    for i, v in enumerate(upper):
        opposite, = [u for u in lower if keys(u, v) not in incidence]
        angle = 2 * i * sp.pi / 3
        x, y = h * sp.cos(angle), h * sp.sin(angle)
        coordinates[v] = sp.Matrix([PHI*x, PHI*y, h])
        coordinates[opposite] = sp.Matrix([-x, -y, 0])
    for e in incidence:
        d = coordinates[e[0]] - coordinates[e[1]]
        expected = PHI if all(v in upper for v in e) else 1
        assert sp.simplify(d.dot(d) - expected**2) == 0
    record = dict(source=MODEL, parameter_a='common short base', parameter_b='second Z leg',
                  edge_lengths=[[e, str(x)] for e, x in lengths.items()],
                  core_at_a_zero_b_one=core, upper=upper, lower=lower,
                  core_vertices={v: list(map(str, p)) for v,p in coordinates.items()},
                  base_rotation_degrees=60, height_squared=str(height_squared),
                  other_endpoint=contracted_facets(model['faces'], lengths, {a: 1, b: 0}))
    save(OUT / 'parquet-c5-golden-antiprism.json.gz', record)
    print('Checked both endpoints, all edge lengths, and eight triangular facets at a=0.')


if __name__ == '__main__':
    run()
