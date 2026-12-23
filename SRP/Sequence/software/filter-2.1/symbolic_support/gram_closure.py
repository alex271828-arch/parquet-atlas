"""Division-free four-sphere compatibility, before the target height.

For placed centers a,b,c,d and a proposed point x, let e_i be the three
center differences from a, H their Gram matrix, R=|x-a|^2, and
m_i=(R+H_ii-|x-(a+e_i)|^2)/2.  The augmented Gram matrix

                       K = [[H,m],[m^T,R]]

must be positive semidefinite and have determinant zero in R^3.  These
conditions hold at singular center configurations too.  We add det(K)=0
and the six nontrivial proper principal minors containing the last row.
Center-only minors and the prescribed positive R are redundant.

The old fourth-neighbor norm equals -4*G*det(K), where G is the original
three-center Gram determinant.  Computing det(K) directly removes that
extraneous factor without dividing by G or assuming it is nonzero.

Only prescribed or exactly completed distances are used.  A recorded
sphere pivot is combined with each additional already-placed neighbor;
all existing equations and signed heights remain in the copied model.
"""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json

from .proper_lifts import _DAG, _edge, completed_face_metric


class _AppendDAG(_DAG):
    """Append with hash-consing while preserving every existing gate index."""
    def __init__(self, nodes):
        self.nodes = nodes
        self.memo = {}
        for i, (op, *args) in enumerate(nodes):
            if op in ('+', '*'):
                args.sort()
            self.memo.setdefault((op, *args), i)
        self.zero = self.memo.get(('int', 0))
        if self.zero is None:
            self.zero = len(nodes)
            nodes.append(['int', 0])
            self.memo[('int', 0)] = self.zero
        self.one = self.node('int', 1)

    def add(self, a, b):
        return self.node('+', a, b)

    def sum(self, terms):
        result = self.zero
        for term in terms:
            result = self.add(result, term)
        return result

    def rational(self, value):
        value = Q(value)
        numerator = self.node('int', value.numerator)
        return numerator if value.denominator == 1 else self.node(
            '/', numerator, self.node('int', value.denominator))

    def constant(self, value):
        a, b = value
        result = self.rational(a)
        if b:
            # Physical cot(pi/5)^2 = 1 + 2/sqrt(5).
            cot = self.node('var', 'corner_5')
            sqrt5 = self.mul(self.rational(Q(5, 2)),
                             self.sub(self.mul(cot, cot), self.one))
            result = self.add(result, self.mul(self.rational(b), sqrt5))
        return result


def _gram_gates(dag, H, m, radius):
    """Return (4x4 determinant, target-containing 2x2/3x3 minors).

    Cofactor formulas use no variable denominator and are polynomial
    identities, including when the center Gram matrix has deficient rank.
    """
    two = dag.node('int', 2)
    square = lambda x: dag.mul(x, x)
    minors = []
    for i in range(3):
        minors.append(((i, 3), dag.sub(dag.mul(H[i][i], radius), square(m[i]))))
    for i, j in combinations(range(3), 2):
        center_minor = dag.sub(dag.mul(H[i][i], H[j][j]), square(H[i][j]))
        mixed = dag.sum([
            dag.mul(H[j][j], square(m[i])),
            dag.mul(H[i][i], square(m[j])),
            dag.sub(dag.zero, dag.mul(two, dag.mul(H[i][j], dag.mul(m[i], m[j])))),
        ])
        minors.append(((i, j, 3), dag.sub(dag.mul(radius, center_minor), mixed)))
    a, b, c = H[0]
    d, e = H[1][1], H[1][2]
    f = H[2][2]
    cofactors = [
        [dag.sub(dag.mul(d, f), square(e)),
         dag.sub(dag.mul(c, e), dag.mul(b, f)),
         dag.sub(dag.mul(b, e), dag.mul(c, d))],
        [None, dag.sub(dag.mul(a, f), square(c)),
         dag.sub(dag.mul(b, c), dag.mul(a, e))],
        [None, None, dag.sub(dag.mul(a, d), square(b))],
    ]
    det_H = dag.sum([dag.mul(a, cofactors[0][0]),
                     dag.mul(b, cofactors[0][1]),
                     dag.mul(c, cofactors[0][2])])
    quadratic = dag.sum(
        [dag.mul(square(m[i]), cofactors[i][i]) for i in range(3)] +
        [dag.mul(two, dag.mul(dag.mul(m[i], m[j]), cofactors[i][j]))
         for i, j in combinations(range(3), 2)])
    return dag.sub(dag.mul(radius, det_H), quadratic), minors


def augment(model, faces):
    """Return a copied model and an input-derived Gram-condition report.

    This is a necessary-condition filter, not a construction or a change of
    sign variables.  A failed applicability check leaves that row unused.
    """
    digest = sha256(json.dumps(faces, separators=(',', ':')).encode()).hexdigest()
    if model['faces_sha256'] != digest:
        raise ValueError('Face list and Gram circuit differ')
    # Appending gates never changes an existing node or assertion.
    result = dict(model, nodes=list(model['nodes']), assertions=list(model['assertions']))
    report = dict(rule='direct augmented Gram compatibility for four spheres',
                  faces_sha256=digest, applications=[], skipped_rows=[],
                  original_gates=len(model['nodes']), added_equalities=0,
                  added_nonstrict_inequalities=0,
                  coverage='All original constraints and height signs retained; singular centers are not discarded.')
    coords = dict(zip(model['labels'], model['positions']))
    dag = _AppendDAG(result['nodes'])
    if 'face_chord_gates' in model:
        distances = {(a,b):gate for a,b,gate in model['face_chord_gates']}
        constant = lambda gate: gate
        report['completed_distances'] = 0
    else:
        distances, proofs, contradiction = completed_face_metric(tuple(map(tuple,faces)))
        report['completed_distances'] = len(proofs)
        if contradiction is not None:
            report.update(status='unchanged', reason='existing exact distance contradiction',
                          distance_contradiction=contradiction, added_gates=0)
            return result, report
        constant = dag.constant
    rows = [dict(vertex=h['vertex'], centers=h['centers'], node=h['node'],
                 source='height', step=h.get('step')) for h in model['heights']]
    rows.extend(dict(vertex=r['vertex'], centers=r['centers'], node=r['node'],
                     extra_center=r.get('extra_center'), source='fourth_neighbor',
                     step=r.get('step'))
                for r in model.get('closures', [])
                if r.get('kind') == 'fourth_neighbor' and
                all(k in r for k in ('vertex', 'centers', 'node')))
    seen = set()
    old_assertions = {tuple(row) for row in result['assertions']}

    def assertion(kind, gate):
        row = (kind, gate, dag.zero)
        if row not in old_assertions:
            result['assertions'].append(list(row))
            old_assertions.add(row)
            key = 'added_equalities' if kind == '=' else 'added_nonstrict_inequalities'
            report[key] += 1

    def squared_distance(u, v):
        value = distances.get(_edge(u, v))
        if value is not None:
            return constant(value)
        difference = dag.minus(coords[u], coords[v])
        return dag.dot(difference, difference)

    for row in rows:
        vertex, pivot, cutoff = row['vertex'], row['centers'], row['node']
        if (len(pivot) != 3 or len(set([vertex, *pivot])) != 4 or
                any(v not in coords or max(coords[v]) >= cutoff for v in pivot) or
                any(_edge(vertex, v) not in distances for v in pivot)):
            report['skipped_rows'].append(dict(vertex=vertex, source=row['source'],
                reason='pivot coordinates or prescribed radii unavailable before target height'))
            continue
        extras = [w for w in model['labels'] if w not in [vertex, *pivot]
                  and max(coords[w]) < cutoff and _edge(vertex, w) in distances]
        for extra in extras:
            centers = [*pivot, extra]
            key = (vertex, tuple(sorted(centers)))
            if key in seen:
                continue
            seen.add(key)
            anchor, *others = centers
            vectors = [dag.minus(coords[v], coords[anchor]) for v in others]
            H = [[None] * 3 for _ in range(3)]
            for i, v in enumerate(others):
                H[i][i] = squared_distance(anchor, v)
            for i, j in combinations(range(3), 2):
                known = distances.get(_edge(others[i], others[j]))
                value = (dag.mul(dag.rational(Q(1, 2)),
                                 dag.sub(dag.add(H[i][i], H[j][j]), constant(known)))
                         if known is not None else dag.dot(vectors[i], vectors[j]))
                H[i][j] = H[j][i] = value
            radius = constant(distances[_edge(vertex, anchor)])
            m = [dag.mul(dag.rational(Q(1, 2)), dag.sub(dag.add(radius, H[i][i]),
                    constant(distances[_edge(vertex, v)]))) for i, v in enumerate(others)]
            determinant, minors = _gram_gates(dag, H, m, radius)
            assertion('=', determinant)
            for indices, gate in minors:
                assertion('>=', gate)
            report['applications'].append(dict(vertex=vertex, centers=centers,
                source=row['source'], step=row['step'], source_height_gate=cutoff,
                determinant_gate=determinant,
                principal_minors=[dict(indices=list(indices), gate=gate) for indices, gate in minors],
                squared_radii=[distances[_edge(vertex,v)] if 'face_chord_gates' in model else [str(q) for q in distances[_edge(vertex,v)]] for v in centers],
                identity='old fourth-neighbor norm = -4 * original pivot Gram determinant * det(K)',
                applicability='Four distinct placed center labels and four exact prescribed or completed squared radii; no rank hypothesis.'))
    report.update(status='augmented' if report['applications'] else 'unchanged',
                  added_gates=len(result['nodes']) - report['original_gates'])
    result['direct_gram_closure'] = report
    return result, report
