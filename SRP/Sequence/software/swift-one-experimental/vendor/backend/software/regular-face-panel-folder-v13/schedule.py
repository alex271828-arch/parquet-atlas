"""Build a finite reconstruction over at most two true edge folds, including triangles."""
from itertools import combinations
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
V12 = HERE.parent / 'regular-face-fold-intersections-v12'
sys.path.insert(0, str(V12 / 'experiments/panel-strategy'))
from incidence import PanelCore


def make_schedule(faces):
    pattern = PanelCore(faces, allow_triangles=True)
    panel_count = len(pattern.core)
    # Require the schedule to span the entire sphere, including triangle-only inputs.
    pattern.core = pattern.available
    plan = pattern.any_start()
    plan['panel_vertex_count'] = panel_count
    plan['vertex_count'] = len(pattern.labels)
    plan['witness'] = None
    if not plan['complete']:
        return plan

    base = plan['face']
    known = set(pattern.faces[base])
    by_label = {v: i for i, v in enumerate(pattern.labels)}
    contacts = [(v, frozenset().union(*(pattern.faces[i] for i in ids)),
                 list(zip(ids, ids[1:] + ids[:1]))) for v, ids in pattern.contacts]
    steps = []
    for next_fold in [*plan['seed_folds'], None]:
        while True:
            panel = next((i for i, f in pattern.faces.items()
                          if f - known and len(f & known) >= 3), None)
            if panel is not None:
                face = pattern.faces[panel]
                anchors = sorted(face & known)[:3]
                steps.append(dict(op='panel', face=panel, anchors=[pattern.labels[a] for a in anchors]))
                known.update(face)
                continue
            contact = next(((v, patch, pair) for v, patch, neighbors in contacts if patch-known
                            for pair in neighbors if all(pattern.faces[i] <= known for i in pair)), None)
            if contact:
                vertex, patch, pair = contact
                steps.append(dict(op='contact', vertex=pattern.labels[vertex], faces=list(pair)))
                known.update(patch)
                continue

            # Prefer a vertex that yields fourth and further checks immediately.
            targets = [(v, sorted(pattern.chords[v] & known)) for v in pattern.available-known]
            targets = [(v, a) for v, a in targets if len(a) >= 3]
            if not targets:
                break
            vertex, available = min(targets, key=lambda row: (-len(row[1]), row[0]))
            # Fixed distances between sphere centers simplify the Gram determinant.
            anchors = min(combinations(available, 3), key=lambda a: (
                -sum(j in pattern.chords[i] for i, j in combinations(a, 2)), a))
            steps.append(dict(op='three_spheres', vertex=pattern.labels[vertex],
                              anchors=[pattern.labels[a] for a in anchors]))
            known.add(vertex)
        if next_fold is None:
            break
        edge = tuple(sorted(by_label[v] for v in next_fold))
        i, j = next((i, j) for i, j, e in pattern.hinges if e == edge
                    and pattern.faces[i] <= known and not pattern.faces[j] <= known)
        steps.append(dict(op='fold', edge=next_fold, from_face=i, to_face=j))
        known.update(pattern.faces[j])

    if known != pattern.available:
        raise ArithmeticError('The finite reconstruction did not span the input')
    plan['witness'] = dict(reached_vertices=len(known), steps=steps)
    return plan


def alternate_sphere_anchors(faces, plan):
    """Change the reconstruction order while keeping the same gauge and directed hinge."""
    if not plan['complete'] or len(plan['seed_folds'])!=1:
        return None
    pattern = PanelCore(faces, allow_triangles=True)
    pattern.core = pattern.available
    witness = pattern.witness(plan)
    old = plan['witness']['steps']
    new = witness['steps']
    if new==old or witness['reached_vertices']!=len(pattern.available):
        return None
    if [s for s in old if s['op']=='fold'] != [s for s in new if s['op']=='fold']:
        return None
    return dict(plan,witness=witness)
