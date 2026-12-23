"""Public cyclic-interface docking, plus the legacy complete-belt adapter.

Open arcs and closed belts use the same exact inference/placement core. Each
intrinsic shape is handled under SO(3); its reflection is a separate input bank.
Metric placement makes no assertion of embedding or star-shapedness.
"""
from collections import defaultdict
from itertools import combinations
import sympy as S

from .arithmetic import ExactArithmetic, Undecided, chord_squared


def _incidence(faces, fixed, moving):
    if fixed & moving or fixed | moving != {v for f in faces for v in f}:
        return None
    by_edge, actual, cross_ids = {}, [], []
    for fi, f in enumerate(faces):
        fs = set(f)
        if len(fs) != len(f):
            return None
        if fs <= fixed or fs <= moving:
            continue
        if len(f) != 3:
            return None
        av, bv = fs & fixed, fs & moving
        if len(av) == 2 and len(bv) == 1:
            edge = frozenset(av)
            if edge in by_edge:
                return None
            by_edge[edge] = next(iter(bv))
        elif len(av) != 1 or len(bv) != 2:
            return None
        actual.append(frozenset(fs)); cross_ids.append(fi)
    n = len(by_edge)
    if n < 5 or len(actual) != 2*n or len(set(by_edge.values())) != n:
        return None
    neighbors = defaultdict(set)
    for edge in by_edge:
        u, v = sorted(edge)
        neighbors[u].add(v); neighbors[v].add(u)
    if len(neighbors) != n or any(len(vs) != 2 for vs in neighbors.values()):
        return None
    cycle, previous = [min(neighbors)], None
    while True:
        successor = min(neighbors[cycle[-1]] - ({previous} if previous is not None else set()))
        if successor == cycle[0]:
            break
        if successor in cycle or len(cycle) >= n:
            return None
        previous, cycle = cycle[-1], cycle + [successor]
    if len(cycle) != n:
        return None
    other = [by_edge[frozenset((cycle[i], cycle[(i+1)%n]))] for i in range(n)]
    expected = {frozenset((cycle[i], cycle[(i+1)%n], other[i])) for i in range(n)}
    expected.update(frozenset((cycle[(i+1)%n], other[i], other[(i+1)%n])) for i in range(n))
    if len(set(actual)) != 2*n or set(actual) != expected:
        return None
    return cycle, other, cross_ids




def _regular(points, labels, a):
    for i, j in combinations(range(len(labels)), 2):
        d = a.sub(points[labels[i]], points[labels[j]])
        if not a.equal(a.dot(d, d), chord_squared(len(labels), j-i)):
            return False
    return True


def try_pair(faces, fixed_points, moving_points, distances, coincidences=(),
             arithmetic=None, progress=None, interface=None):
    """Use the common cyclic-interface theorem for any pair in a larger graph."""
    from .regular_interfaces import recognize, place
    a = arithmetic or ExactArithmetic()
    try:
        interface = interface or recognize(faces,fixed_points,moving_points,a)
        if interface is None:
            return None
        answer = place(interface,fixed_points,moving_points,distances,coincidences,a)
        if progress:
            progress('cyclic rigid-component docking',samples=interface['sample_count'],
                     placements=len(answer['poses']))
        return answer
    except Undecided:
        return None


def try_join(faces, fixed_points, moving_points, arithmetic=None, progress=None):
    """Legacy complete-belt entry point, using the same core as open arcs.

    Retains the old domain check/API for callers requesting an entire ordinary
    antiprism annulus. Assembly itself calls try_pair for arbitrary interfaces.
    """
    incidence = _incidence(faces,set(fixed_points),set(moving_points))
    if incidence is None:
        return None
    fixed_cycle,moving_cycle,cross_ids = incidence
    a = arithmetic or ExactArithmetic()
    try:
        if not _regular(fixed_points,fixed_cycle,a) or not _regular(moving_points,moving_cycle,a):
            return None
        distances=[]; seen=set()
        for fi,face in enumerate(faces):
            if set(face) <= set(fixed_points) or set(face) <= set(moving_points):
                points=fixed_points if set(face) <= set(fixed_points) else moving_points
                if not _regular(points,face,a):
                    return dict(status='empty',complete=True,poses=[],
                                proof=dict(reason='Invalid contained component face',face=fi))
            for i,j in combinations(range(len(face)),2):
                u,v=face[i],face[j]
                if u in moving_points and v in fixed_points:
                    u,v=v,u
                if u in fixed_points and v in moving_points and (u,v) not in seen:
                    distances.append((u,v,chord_squared(len(face),j-i)));seen.add((u,v))
        answer=try_pair(faces,fixed_points,moving_points,distances,arithmetic=a,progress=progress)
        if answer is None:
            return None
        for pose in answer['poses']:
            pose['points']={**pose['component_points'][0],**pose['component_points'][1]}
        answer['face_indices']=list(range(len(faces)))
        answer['proof'].update(polygon_size=len(fixed_cycle),fixed_cycle=fixed_cycle,
                               moving_cycle=moving_cycle,cross_faces=cross_ids)
        answer['method']='Cyclic-interface component docking'
        return answer
    except Undecided:
        return None
