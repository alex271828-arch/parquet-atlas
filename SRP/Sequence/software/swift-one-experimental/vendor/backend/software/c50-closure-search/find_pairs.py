"""Survey an oriented face list for two-fold closing equations. Planning does not exclude placements."""
import argparse
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path
from time import monotonic

ROOT = Path(__file__).resolve().parent
for component in ('interfaces', 'contact', 'direct', 'loops'):
    sys.path.insert(0, str(ROOT / component))

from interfaces import scan as scan_patches
from arm_scan import scan as scan_arms
from extra import registered
from scan import incidence, survey as scan_cycles
from search import recognize


def normalized_faces(rows):
    if not isinstance(rows, list) or not rows:
        raise ValueError('Supply at least one oriented cyclic face')
    for row in rows:
        if not isinstance(row, list) or len(row) < 3 or any(type(v) is not int for v in row) or len(set(row)) != len(row):
            raise ValueError('Each face must be a simple cycle of at least three integer vertex labels')
    labels = sorted(set().union(*map(set, rows)))
    index = {label: i for i, label in enumerate(labels)}
    faces = [[index[v] for v in row] for row in rows]
    sides = Counter((a,b) for f in faces for a,b in zip(f, f[1:]+f[:1]))
    if any(count != 1 or sides[b,a] != 1 for (a,b), count in sides.items()):
        raise ValueError('Each directed edge must occur once, with its reverse on the adjacent face')
    neighbors, _ = incidence(faces)
    reached = {0}
    todo = [0]
    while todo:
        others = set(neighbors[todo.pop()]) - reached
        todo.extend(others)
        reached.update(others)
    if len(reached) != len(faces):
        raise ValueError('The surface must be connected through edges')
    return labels, faces


def main(args):
    begin = monotonic()
    raw = args.input.read_bytes()
    labels, faces = normalized_faces(json.loads(raw)['faces'])
    patch = scan_patches(faces)
    arms = scan_arms(faces, args.lifts, checkpoint=args.out.with_name('arm-planning.json'))
    cycles = scan_cycles(faces, args.cycle_length)
    pairs = [p for p in arms['pairs_with_arms'] if 'score' in p]
    best = min((tuple(p['score']) for p in pairs), default=None)
    contacts = []
    for model in recognize(faces):
        if not registered(model, faces):
            continue
        left, right = model['left_ends']
        outer_face = next(f for f in faces if len(f) == 5 and left in f and right in f and
                          (f.index(left) - f.index(right)) % 5 in (1,4))
        orientation = 1 if outer_face[(outer_face.index(left)+1)%5] == right else -1
        last = outer_face[(outer_face.index(right)+orientation)%5]
        contacts.append(dict(folds=[[model['roles']['o'], model['roles']['e']],
                                   [model['roles']['e'], model['roles']['x']]],
                             mobile_panel=outer_face,
                             disk_closing_unit_edges=[[left, right], [model['roles']['tip'], last]],
                             alternative_four_unit_anchors=model['four_centers'],
                             common_unit_neighbor=model['missing_vertex']))
    result = dict(input_sha256=hashlib.sha256(raw).hexdigest(), local_to_input_label=labels,
                  scope='Face-list planning only. Labels in the results index local_to_input_label. No metric or admissibility conclusion.',
                  one_fold_patches=patch['patch_shapes'], surplus_bar_matches=patch['docking_candidates'],
                  two_free_chord_matches=patch['two_chord_overlaps'], physical_hinge_pairs=arms['pairs'],
                  lift_limit=args.lifts, schedules_with_two_targets=len(pairs), best_score=best,
                  shortest_schedules=[p for p in pairs if tuple(p['score']) == best],
                  contact_equations=contacts, max_cycle_length=args.cycle_length,
                  hinge_cycles=cycles['cycle_counts'], relabeling_group_order=cycles['group_order'],
                  seconds=monotonic()-begin)
    with args.out.open('x') as out:
        json.dump(result, out, indent=2)
    print('Matching patches:', len(result['surplus_bar_matches']),
          '| shortest hinge pairs:',len(result['shortest_schedules']),
          '| contact orientations:',len(contacts), '| seconds:',round(result['seconds'],2))
    for model in contacts:
        print('Folds and closing unit edges in input labels:',
              [[labels[v] for v in e] for e in model['folds']],
              [[labels[v] for v in e] for e in model['disk_closing_unit_edges']])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--lifts', type=int, choices=range(1,9), default=5)
    parser.add_argument('--cycle-length', type=int, choices=range(3,11), default=8)
    main(parser.parse_args())
