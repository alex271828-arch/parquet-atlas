"""Shared dihedrals and adjacent face angles on exposed octagon-layer edges.

The vertices are in cyclic rim order. Each records the incident sectors
already supplied by the layer from the backward rim ray to the forward ray.
When these sectors use at least pi, the remaining link has at most two
sectors, giving a finite exhaustive list of possible folds on the rim.
"""
from dataclasses import dataclass
from functools import cache
from itertools import product
import json
from pathlib import Path

from parquet_hp_outer import neighbors, words
from parquet_layer_belts import layer_cycle
from parquet_layer_links import (angle, convex, dot, extra_rays, fold_cosine, fold_id, gap_label,
                                known_rays)
from parquet_mixed_chains import trig
from parquet_octagon_anchored import FACE


@dataclass(frozen=True)
class RimVertex:
    labels: tuple
    folds: tuple  # interned algebraic cosines


def rim_cycle(panels, corners, spokes):
    """Return all rim vertices, including tips and corners internal to a panel arc."""
    slots = []
    for p, c, (left, right) in zip(panels, corners, spokes):
        if c:
            slots.append((c[1:], fold_id(left)))
        slots.append((p[:1:-1], fold_id(right)))
    open_arcs = [i for i, (path, _) in enumerate(slots) if len(path) > 1]
    if not open_arcs:
        raise ValueError("The entire rim has collapsed to an apex")
    vertices = []
    for i in open_arcs:
        path = slots[i][0]
        vertices.extend(RimVertex((a,), ()) for a in path[1:-1])
        labels = [path[-1]]
        folds = []
        j = (i+1) % len(slots)
        while True:
            path, fid = slots[j]
            labels.append(path[0])
            folds.append(fid)
            if len(path) > 1:
                break
            j = (j+1) % len(slots)
        vertices.append(RimVertex(tuple(labels), tuple(folds)))
    return tuple(vertices)


def link_fold(rays, labels, i):
    c, s = trig(labels[i-1], True)
    d, t = trig(labels[i], True)
    return fold_id((dot(rays[i-1], rays[(i+1) % len(rays)])-c*d)/(s*t))


@cache
def completions(labels, folds):
    """List full links when the remaining sector budget is at most pi."""
    budget = 2-sum(angle(a) for a in labels)
    if budget > 1:
        raise ValueError("The missing chain may have a free dihedral")
    rays = known_rays(labels, folds)
    g = dot(rays[0], rays[-1])
    if g == 1:
        return [(rays[:-1], labels)] if budget > 0 and convex(rays[:-1]) else []
    if budget <= 0 or g == -1 or not convex(rays):
        return []
    cases = []
    label = gap_label(g, budget)
    if label is not None:
        cases.append((rays, labels+(label,)))
    for a, b in product((3, 4, 5), repeat=2):
        if angle(a)+angle(b) < budget:
            w = extra_rays(rays, g, a, b)
            if w is not None and convex([*rays, w]):
                cases.append(([*rays, w], labels+(a,b)))
    return cases


@cache
def finite_menu(vertex):
    if sum(map(angle, vertex.labels)) < 1:
        return None
    cases = set()
    k = len(vertex.labels)
    for rays, labels in completions(vertex.labels, vertex.folds):
        if len(labels) == k:
            z = link_fold(rays, labels, 0)
            cases.add((labels[-1], z, labels[0], z, False))
        else:
            cases.add((labels[-1], link_fold(rays,labels,0),
                       labels[k], link_fold(rays,labels,k), len(labels) == k+1))
    return cases


def common_edge_ok(left, right):
    return any(x == y and b in neighbors(a)
               for _, _, a, x, _ in left for b, y, _, _, _ in right)


def finite_edge_obstruction(vertices):
    for i, v in enumerate(vertices):
        one = finite_menu(v)
        two = finite_menu(vertices[(i+1) % len(vertices)])
        if one is not None and two is not None and not common_edge_ok(one, two):
            return i
    return None


@cache
def entered_menu(vertex, previous_label, fold):
    """At a flexible vertex, attach the sector known across the incoming edge."""
    available = finite_menu(vertex)
    incoming_labels = neighbors(previous_label)
    if available is not None:
        return tuple(s for s in available if s[0] in incoming_labels and s[1] == fold)
    results = set()
    for a in incoming_labels:
        labels = (a,) + vertex.labels
        used = sum(map(angle,labels))
        if used >= 2:
            continue
        if used < 1:
            raise ValueError("The entered link still has a free dihedral")
        k = len(labels)
        for rays, arcs in completions(labels, (fold,) + vertex.folds):
            # A closed augmented chain means the added sector already spans
            # both rim edges. Otherwise take the sector following the forward ray.
            same = len(arcs) == k
            b = a if same else arcs[k]
            j = 0 if same else k
            results.add((a, fold, b, link_fold(rays, arcs, j), same))
    return tuple(sorted(results))


def face_runs(path):
    """Check an exterior face's entire chain of consecutive rim angles."""
    n = len(path)
    breaks = [i for i,s in enumerate(path) if not s[-1]]
    if not breaks:
        word = tuple(s[0] for s in path)
        return word in words(word[0],word[1])
    for i in breaks:
        labels = [path[i][2]]
        j = (i+1) % n
        while path[j][-1]:
            labels.append(path[j][0])
            j = (j+1) % n
        labels.append(path[j][0])
        if not any(w[:len(labels)] == tuple(labels) for w in words(*labels[:2])):
            return False
    return True


def rim_walks(vertices, *, require_face_words=True):
    """Enumerate common-fold cycles, optionally testing full exterior face runs."""
    anchors = [(len(menu), i) for i,v in enumerate(vertices)
               if (menu := finite_menu(v)) is not None]
    if not anchors:
        raise ValueError("Rim propagation requires a vertex with a finite fold menu")
    _, pivot = min(anchors)
    ring = vertices[pivot:]+vertices[:pivot]

    def walk(path):
        _, _, a, d, _ = path[-1]
        if len(path) == len(ring):
            b, e, _, _, _ = path[0]
            if e == d and b in neighbors(a) and (not require_face_words or face_runs(path)):
                yield path[-pivot:] + path[:-pivot] if pivot else path
            return
        for state in entered_menu(ring[len(path)], a, d):
            yield from walk(path+(state,))

    for first in sorted(finite_menu(ring[0])):
        yield from walk((first,))


def rim_witness(vertices):
    """Find one compatible rim state sequence."""
    return next(rim_walks(vertices), None)


def check_rectangle_rims(row):
    spokes = layer_cycle(FACE, row['corner_states'])[2]
    results, witnesses = [], []
    for number, assignment in enumerate(row['survivors'], 1):
        vertices = rim_cycle(assignment['edge_words'], assignment['corner_words'], spokes)
        i = finite_edge_obstruction(vertices)
        if i is not None:
            j = (i+1) % len(vertices)
            results.append({'assignment_index': number, 'incompatible_rim_edge': [i, j],
                            'endpoint_sectors': [vertices[i].labels, vertices[j].labels]})
            continue
        cycle = rim_witness(vertices)
        if cycle is None:
            results.append({'assignment_index': number, 'cyclic_rim_walk_exists': False})
            continue
        assert len(cycle) == len(vertices) and face_runs(cycle)
        for state, successor in zip(cycle, cycle[1:]+cycle[:1]):
            assert fold_cosine(state[3]) == fold_cosine(successor[1])
            assert successor[0] in neighbors(state[2])
        # One witness suffices: count the original marked layer once however
        # many compatible upper sectors or folds it admits.
        witnesses.append({'assignment_index': number, 'rim': [
            {'known_sectors': v.labels, 'incoming_exterior_label': s[0],
             'outgoing_exterior_label': s[2], 'same_exterior_face': s[4],
             'outgoing_dihedral_cosine': repr(fold_cosine(s[3]))}
            for v,s in zip(vertices,cycle)]})
    return {'surviving_assignment_indices': [w['assignment_index'] for w in witnesses],
            'obstructions': results, 'rim_witnesses': witnesses}


def census():
    from flint import ctx
    from parquet_layer_lengths import tzttzt_witness
    from parquet_octagon_rim_44 import certify as trapezoid_test
    from parquet_octagon_rim_pentagons import check_belt as pentagon_test
    from parquet_octagon_rim_rectangles import census as closed_prism_witnesses

    source = Path(__file__).resolve().parents[1] / 'output' / 'parquet-octagon-anchored-layers.json'
    data = json.loads(source.read_text())
    assert tuple(data['seed']) == FACE
    by_index = {row['belt_index']: row for row in data['belts']}
    rows = []
    with ctx.workprec(192):
        realized = {r['belt_index']: r['closed_witness_indices']
                    for r in closed_prism_witnesses(data['belts'])}
        # Replay a realized layer outside the six belts as a positive control.
        control = by_index[data['checks']['TZTTZT']['belt_index']]
        spokes = layer_cycle(FACE, control['corner_states'])[2]
        assert rim_witness(rim_cycle(*tzttzt_witness(), spokes)) is not None
        for index in (2, 3, 34, 41, 42, 44):
            r = by_index[index]
            if index in (2, 41):
                detail = check_rectangle_rims(r)
                assert detail['surviving_assignment_indices'] == realized[index]
                detail['verified_closed_witness_indices'] = realized[index]
            elif index in (3, 42):
                detail = pentagon_test(index, r)
            else:
                detail = {'surviving_assignment_indices': [],
                          'shared_trapezoid_edge_obstruction': trapezoid_test(r)}
            rows.append({'belt_index': index, 'before_rim': len(r['survivors']),
                         'after_rim': len(detail['surviving_assignment_indices']), **detail})
    return {'source_census': source.name, 'assignment_numbering': 'One-based order within each source belt.',
            'counted_object': 'Marked one-layer face-word assignment up to its belt stabilizer. '
                              'Each is counted once regardless of its compatible rim completions.',
            'positive_control_TZTTZT': True, 'total_before_rim': sum(r['before_rim'] for r in rows),
            'total_after_rim': sum(r['after_rim'] for r in rows), 'belts': rows}


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
