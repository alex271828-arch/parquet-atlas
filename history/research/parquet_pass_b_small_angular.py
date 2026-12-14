"""Exact compatibility of unit edge directions and convex vertex cones.

For a face, fix two unit frame vectors separated by 60, 72, or 90 degrees.
All oriented boundary directions have coordinates in Q(sqrt(5)) in this frame.
The two expressions at each edge must sum to zero. Row reduction leaves a
small set of free spatial vectors. The Gram equations and strict determinant
signs below are necessary for a convex realization, independently of lengths.
"""
from functools import cache

import z3
from sympy import QQ, sqrt
from sympy.polys.matrices import DomainMatrix

from parquet_sixty_q27_core_geometry import CoreTopology

PENTAGON_FIELD = QQ.algebraic_field(sqrt(5))
SQRT_FIVE = PENTAGON_FIELD.from_sympy(sqrt(5))


def determinant(a, b, c):
    return sum(a[i]*(b[(i+1) % 3]*c[(i+2) % 3]-b[(i+2) % 3]*c[(i+1) % 3])
               for i in range(3))


def directions(t, field):
    one, zero = field.one, field.zero
    raw, gram = {}, []
    for face in t.faces:
        labels = {t.label[d] for d in face}
        if labels == {4}:
            twice_cos = zero
        elif labels == {5}:
            twice_cos = (SQRT_FIVE-one)/2
        else:
            assert labels <= {3, 6}
            twice_cos = one
        gram.append(twice_cos/2)
        a, b = one, zero
        for d in face:
            raw[d] = (a,b)
            steps = 2 if t.label[t.follow[d]] == 3 else 1
            for _ in range(steps):
                a,b = -b, a+twice_cos*b
        assert (a,b) == (one,zero)
    return raw, gram


def angular_verdict(code, timeout_ms=20000):
    t = CoreTopology(code)
    field = PENTAGON_FIELD if 5 in t.label else QQ
    zero, one = field.zero, field.one
    nf = len(t.faces)
    raw, within = directions(t, field)
    eq = []
    for d,e in enumerate(t.twin):
        if d < e:
            row = [zero]*(2*nf)
            for h in (d,e):
                start = 2*t.fid[h]
                row[start:start+2] = raw[h]
            eq.append(row)
    kernel = DomainMatrix(eq, (len(eq), 2*nf), field).to_sparse().nullspace().transpose()
    if kernel.shape[1] < 3:
        return 'unsat'
    ns = kernel.to_list()
    dim = kernel.shape[1]
    rays = []
    for d in range(len(t.label)):
        a,b = raw[d]
        i = 2*t.fid[d]
        rays.append([a*x+b*y for x,y in zip(ns[i],ns[i+1])])

    # Three successive extreme rays of a strictly convex polyhedral cone
    # are independent. Use them as a spatial basis and extend algebraically.
    star = min(t.stars, key=len)
    anchors = star[:3]
    identity = [[one if i==j else zero for i in range(dim)] for j in range(dim)]
    basis = DomainMatrix([rays[d] for d in anchors]+identity, (dim+3, dim), field)
    _, pivots = basis.transpose().rref()
    if tuple(pivots[:3]) != (0,1,2):
        return 'unsat'
    transform = basis.extract(pivots, list(range(dim))).inv()
    frame_rows = (DomainMatrix(ns, (2*nf,dim), field)*transform).to_list()
    ray_rows = (DomainMatrix(rays, (len(rays),dim), field)*transform).to_list()

    # Solve the affine Gram equations before imposing dimension three. On most
    # of the maps in this chapter only a single Gram parameter survives.
    pairs = [(i,j) for i in range(dim) for j in range(i,dim)]
    def coefficients(a, b, right):
        return [a[i]*b[j]+(a[j]*b[i] if i != j else zero)
                for i,j in pairs] + [right]
    rows = []
    for i, right in enumerate(within):
        a,b = frame_rows[2*i:2*i+2]
        rows.extend((coefficients(a,a,one), coefficients(b,b,one), coefficients(a,b,right)))
    rref, pivots = DomainMatrix(rows, (len(rows),len(pairs)+1), field).to_sparse().rref()
    if len(pairs) in pivots:
        return 'unsat'
    free = sorted(set(range(len(pairs)))-set(pivots))
    solver = z3.SolverFor('QF_NRA')
    solver.set(timeout=timeout_ms)
    sqrt5 = z3.Real('sqrt5')
    if field is PENTAGON_FIELD:
        solver.add(sqrt5*sqrt5 == 5, sqrt5 > 0)

    @cache
    def scalar(a):
        if field is QQ:
            return z3.RealVal(str(a))
        return sum((z3.RealVal(str(q))*(sqrt5 if i else 1)
                    for i,q in enumerate(reversed(a.to_list()))), z3.RealVal(0))

    def norm(a):
        return z3.simplify(a, som=True)
    entries = {i:z3.Real(f'g{i}') for i in free}
    for i, row in zip(pivots, rref.to_list()):
        entries[i] = norm(scalar(row[-1])-sum(scalar(row[j])*entries[j]
                                             for j in free if row[j]))
    G = [[None]*dim for _ in range(dim)]
    for index, (i,j) in enumerate(pairs):
        G[i][j] = G[j][i] = entries[index]
    H = [r[:3] for r in G[:3]]
    delta = norm(determinant(*H))
    solver.add(H[0][0] > 0, norm(H[0][0]*H[1][1]-H[0][1]**2) > 0, delta > 0)
    # With a positive definite anchor block H, the Schur complement has to
    # vanish. This gives exactly rank three and positive semidefiniteness.
    def cross(a,b):
        return [norm(a[(k+1)%3]*b[(k+2)%3]-a[(k+2)%3]*b[(k+1)%3]) for k in range(3)]
    adj = [cross(H[(j+1)%3], H[(j+2)%3]) for j in range(3)]
    for i in range(3,dim):
        dual = [norm(sum(a*b for a,b in zip(row,G[i][:3]))) for row in adj]
        for j in range(i,dim):
            solver.add(norm(delta*G[i][j]-sum(a*b for a,b in zip(dual,G[j][:3]))) == 0)
    # Coordinates obtained by taking inner products with the three anchors
    # differ from anchor-basis coordinates by H, a positive determinant.
    def project(row):
        return tuple(norm(sum(scalar(x)*G[j][i] for j,x in enumerate(row) if x))
                     for i in range(3))
    # prev(anchors[1]) is opposite anchors[0]. For this oriented face
    # corner and outgoing third edge anchors[2], the determinant in the
    # distinguished basis is -1. Every other nonincident outgoing ray must
    # point strictly to the same side of its oriented facet plane.
    edges = [project(r) for r in ray_rows]
    signs = set()
    for s in t.stars:
        for d in s:
            prev = t.prev[d]
            for h in s:
                if h not in (d,t.twin[prev]):
                    value = norm(determinant(edges[prev],edges[d],edges[h]))
                    inequality = z3.simplify(value < 0)
                    if z3.is_false(inequality):
                        return 'unsat'
                    if not z3.is_true(inequality):
                        signs.add(inequality)
    solver.add(*signs)
    return str(solver.check())


def audit_outsiders(path):
    """Cross-check all extracatalogue candidates of the saved 49-founder programs."""
    from collections import Counter
    from parquet_pass_b_empty_constructions import empty_targets, read_gz
    from parquet_pass_b_small_lengths import positive_lengths

    candidates = read_gz(path)
    outside = set(candidates) - empty_targets()
    counts = Counter()
    for key in sorted(outside):
        code = candidates[key]
        if not positive_lengths(CoreTopology(code)):
            counts['no positive lengths'] += 1
            continue
        outcome = angular_verdict(code)
        if outcome != 'unsat':
            raise RuntimeError(f'Angular cross-check did not exclude {key}: {outcome}')
        counts['no convex angular frame'] += 1
    print(len(candidates), 'candidate maps', dict(counts))


if __name__ == '__main__':
    import argparse
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('candidates', type=Path, help='gzipped maps from small_programs.py candidates --output')
    audit_outsiders(parser.parse_args().candidates)
