"""Check the 16-vertex benchmark, including its supplementary geometry.

This is a verifier for the saved results only. No part of the generator
imports it. With --regenerate, first rebuild the angular maps from the seven
inventories and compare the full corner-labelled canonical traversals.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from check_shared_growth import growth, metric, require
from mixed_links import test as match_links


def parallel_rectangles(faces):
    # The two triangles give unit edges 04,05,45,47,57 after scaling.
    # Orient x along 01 and y along 03 in the lower rectangle.
    # The bases of the four trapezoids transmit those two directions
    # to the upper rectangle. The proof is in the accompanying README.
    words = {tuple(f['vertices']): f['angles'] for f in faces}
    for ring in [(0,1,2,3), (7,14,15,9)]:
        require(words[ring] == [90]*4, 'rectangle')
    for ring in [(0,4,5), (4,7,5)]:
        require(words[ring] == [60]*3, 'triangle')
    for ring in [(0,5,6,1), (5,7,9,6)]:
        require(words[ring] == [60,120,120,60], 'horizontal trapezoid')
    for ring in [(0,3,8,4), (4,8,14,7)]:
        require(words[ring] == [120,120,60,60], 'vertical trapezoid')

    # The angles at the two triangle tips give the following equations
    # after multiplication by 2. Strict separation makes the heights and
    # their complements positive. Sum the equations to get a contradiction.
    import z3
    s, h, k, H = z3.Reals('s h k H')
    solver = z3.SolverFor('QF_NRA')
    solver.add(h>0, k>0, H>h, H>k, s+2*h*k==1, 2-s+2*(H-h)*(H-k)==1)
    require(solver.check() == z3.unsat, 'parallel support contradiction')


def verify(row):
    faces = metric.face_records(row['faces'])
    label = {60:3, 90:4, 108:5, 120:6}
    recoded = growth.output_map([(f['vertices'], [label[a] for a in f['angles']]) for f in faces])
    require(all(row[key] == recoded[key] for key in ('id', 'canonical_code')), 'map identity')
    decision = row['decision']
    if decision['status'] == 'realized':
        return metric.verify(faces, decision['coordinates'])
    require(decision['status'] == 'excluded', 'unsettled decision')
    stage = decision['stage']
    if stage == 'parallel rectangles':
        parallel_rectangles(faces)
    elif stage == 'shared vertex folds':
        require(match_links(faces, 128)['status'] == 'excluded', stage)
    elif stage == 'closed unit tangent balance':
        from hinge_z_balance import screen
        require(screen(faces)['status'] == 'excluded', stage)
    elif stage == 'positive face closure':
        from hinge_lengths import decide
        require(not decide(faces)[0], stage)
    elif stage == 'forced vertex links':
        require(metric.forced_coordinates(faces)['status'] == 'excluded', stage)
    else:
        raise ValueError(stage)
    return 0


def regenerate():
    requests = [((24-2*u,2,u-2,2,0), True) for u in range(5,12)]
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        result = growth.census(folder, growth.compile_worker(folder,128), requests,
                               bins=128, grid=128, angular_only=True)
        require(result['sewing_exhausted'], 'incomplete angular search')
        return {row['canonical_code'] for row in result['maps']}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('result', type=Path)
    parser.add_argument('--regenerate', action='store_true')
    args = parser.parse_args()
    rows = json.loads(args.result.read_text())['maps']
    codes = {row['canonical_code'] for row in rows}
    require(len(codes) == len(rows) == 25, 'missing or duplicated maps')
    if args.regenerate:
        require(regenerate() == codes, 'different angular output')
    metric.geometry._backend()
    checks = sum(verify(row) for row in rows)
    print(json.dumps(dict(decisions=Counter(row['decision']['status'] for row in rows),
                          strict_support_tests=checks, regenerated=args.regenerate)))
