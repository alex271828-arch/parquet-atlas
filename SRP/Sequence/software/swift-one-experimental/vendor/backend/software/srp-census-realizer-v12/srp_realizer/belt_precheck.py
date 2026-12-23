"""Exact structural flexibility of an even regular-polygon triangle belt.

This only skips choices of a relatively rigid FM extension. It never excludes
an SRP branch. See docs/BELT-FLEX.txt for the one-parameter family and why every
nonempty added-face subset also remains nonfinite.
"""
from collections import defaultdict
from itertools import combinations
import sympy as S

from .arithmetic import ExactArithmetic, Undecided, chord_squared, encode_scalar


def even_regular_triangle_belt(faces, current_face_indices, region, fixed_points,
                               arithmetic=None):
    """Recognize and prove a whole region unsuitable for relative rigidity.

    Return None unless the added faces form precisely the two-triangle-wide
    annulus on an even regular unit polygon: one new vertex per fixed edge,
    connected cyclically by unit edges. Every coordinate of F stays fixed.
    No target number, saved solution or numerical tolerance is used.
    """
    current, region = set(current_face_indices), set(region)
    if not current <= region:
        return None
    fixed = set(fixed_points)
    if fixed != {v for i in current for v in faces[i]}:
        return None
    added = sorted(region-current)
    if not added or any(len(faces[i]) != 3 for i in added):
        return None
    bases = {}
    cross_faces = []
    all_new = set()
    actual = []
    for i in added:
        face = set(faces[i])
        if len(face) != 3:
            return None
        known, new = face & fixed, face-fixed
        all_new.update(new)
        actual.append(frozenset(face))
        if len(known) == 2 and len(new) == 1:
            vertex = next(iter(new))
            if vertex in bases:
                return None
            bases[vertex] = frozenset(known)
        elif len(known) == 1 and len(new) == 2:
            cross_faces.append(i)
        else:
            return None
    n = len(bases)
    if n < 4 or n % 2 or len(added) != 2*n or all_new != set(bases):
        return None
    by_edge = {edge: vertex for vertex, edge in bases.items()}
    if len(by_edge) != n:
        return None
    neighbors = defaultdict(set)
    for edge in by_edge:
        u, v = sorted(edge)
        neighbors[u].add(v)
        neighbors[v].add(u)
    if len(neighbors) != n or any(len(vs) != 2 for vs in neighbors.values()):
        return None
    cycle = [min(neighbors)]
    previous = None
    while True:
        options = neighbors[cycle[-1]] - ({previous} if previous is not None else set())
        successor = min(options)
        if successor == cycle[0]:
            break
        if successor in cycle or len(cycle) >= n:
            return None
        previous = cycle[-1]
        cycle.append(successor)
    if len(cycle) != n:
        return None
    outer = [by_edge[frozenset((cycle[i], cycle[(i+1)%n]))] for i in range(n)]
    expected = {frozenset((cycle[i], cycle[(i+1)%n], outer[i])) for i in range(n)}
    expected.update(frozenset((cycle[(i+1)%n], outer[i], outer[(i+1)%n])) for i in range(n))
    if len(set(actual)) != len(actual) or set(actual) != expected:
        return None
    a = arithmetic or ExactArithmetic()
    try:
        # The complete Euclidean distance matrix identifies an ordinary
        # planar regular polygon up to isometry, including its cyclic order.
        for i, j in combinations(range(n), 2):
            delta = a.sub(fixed_points[cycle[i]], fixed_points[cycle[j]])
            if not a.equal(a.dot(delta, delta), chord_squared(n, j-i)):
                return None
        radius = 1/(2*S.sin(S.pi/n))
        apothem = radius*S.cos(S.pi/n)
        height2 = S.Rational(3,4)-(radius-apothem)**2
        if a.sign(height2) <= 0:
            return None
        # The adjacent-distance derivative at the regular antiprism point is
        # -2*(1-cos(2*pi/n))*radius*sqrt(height2), which is strictly negative.
        if a.sign(radius) <= 0 or a.sign(1-S.cos(2*S.pi/n)) <= 0:
            return None
    except Undecided:
        return None
    return dict(status='nonfinite', every_nonempty_added_subset_nonfinite=True,
        fixed_cycle=cycle, new_cycle=outer, added_faces=added,
        proof=dict(method='Even regular-polygon triangle belt: alternating circle parameters',
            polygon_size=n, fixed_polygon='All pairwise squared chord distances proved exactly',
            height_squared_exact=encode_scalar(height2),
            regular_point='Two equal circle parameters give a regular antiprism belt',
            nonzero_derivative='-2*(1-cos(2*pi/n))*R*sqrt(height_squared) < 0',
            family='Implicit function theorem gives alternating a,b(a), with b\'(a)=-1 at the regular point',
            subset_conclusion='Every new vertex moves; every nonempty added-face subset therefore has infinitely many distinct metric placements',
            noncoincidence='Positive radial coordinates separate new vertices; finitely many fixed-point coincidences can be avoided in a small varying interval',
            scope='Skip relative-rigidity choices only; never exclude the parent SRP branch',
            reference='docs/BELT-FLEX.txt'))
