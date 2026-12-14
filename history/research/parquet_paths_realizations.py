"""Regenerate and check all 1,566 Paths and disjoint paths representatives.

Run python3.10 research/parquet_paths_realizations.py in CRP. The mask order,
point order and site permutations follow the wheel catalogue. The two split
endpoints of every closed contact have identical coordinates, including at
contacts forced closed in every realization of a particular ordinary core.
"""
import argparse
from collections import Counter
import csv
import gzip
import json
from pathlib import Path

import numpy as np

from parquet_empty_nonframe import get_frames, verify
from parquet_pass_b_saturated_parents import remove_caps, unsaturate
from parquet_rim10_search_topology import map_code
from parquet_sixty_q27_contract_maps import contract
from parquet_sixty_trivalent_sweep import fingerprint
from parquet_wheel_catalogue import DATA, entry, CoreTopology
from parquet_wheel_realizations import audit, coordinates


def load_cores():
    src = DATA / 'parquet-atlas-remainder'
    with (src / 'ordinary-cores.csv').open() as stream:
        rows = [r for r in csv.DictReader(stream) if r['group'] == 'Paths']
    assert len(rows) == len({r['core'] for r in rows}) == 684
    assert len({r['template'] for r in rows}) == 202
    with gzip.open(src / 'templates-and-inverses.json.gz', 'rt') as stream:
        archive = json.load(stream)
    for row in rows:
        tid, steps = archive['from_template_to_core'][row['core']]
        code = tuple(map(tuple, archive['templates'][tid]))
        assert tid == row['template'] == fingerprint(code)
        for step in steps:
            code = unsaturate(code, step['open_pairs'])
            if step['remove_cap_faces']:
                code, _ = remove_caps(CoreTopology(code), step['remove_cap_faces'])
        assert row['core'] == fingerprint(code)
        yield row, code


def solve(t, rec):
    """Exclude permanently closed sites from both the fold and length equations."""
    # A representative may omit a site used by an equivalent labelled mask.
    used = {p[i] for p in rec['group'] for m in rec['masks']
            for i in range(len(p)) if m & (1 << i)}
    closed = {v for i, v in enumerate(rec['sites']) if i not in used}
    order = t.points
    masks = rec['masks']
    if closed:
        for v in closed:
            del t.optional[v]
        for d, v in t.vid.items():
            if v in closed:
                t.origin[d] = (v, -1)
        t.points = sorted(set(t.origin.values()))
        masks = [sum(((m >> i) & 1) << j for j, i in enumerate(sorted(used)))
                 for m in masks]
    frame = get_frames(t)
    xyz = coordinates(t, frame, masks)
    audit(t, frame, xyz, masks)
    if closed:
        index = {p: i for i, p in enumerate(t.points)}
        xyz = xyz[:, [index[(v, -1) if v in closed else (v, s)] for v, s in order]]
    return frame, xyz, len(closed)


def check_surface(t, xyz, mask):
    """Recover face cycles from the exported points and test the actual angles."""
    points, vertex = np.unique(xyz, axis=0, return_inverse=True)
    assert len(points) == len(t.stars) + mask.bit_count()
    index = dict(zip(t.points, vertex.tolist()))
    for i, (a, b) in enumerate(t.optional.values()):
        assert (index[a] != index[b]) == bool(mask & (1 << i))
    faces = []
    for face in t.faces:
        ring, word = [], []
        for d in face:
            a = index[t.origin[t.twin[t.prev[d]]]]
            b = index[t.origin[d]]
            if a == b:
                ring.append(b)
                word.append(t.label[d])
            else:
                assert t.label[d] == 3
                ring.extend([a, b])
                word.extend([6, 6])
        faces.append((ring, word))
    model = dict(v=points - points.mean(axis=0), f=faces)
    return map_code(faces, None), verify(model)


def export(path):
    result, ids, totals, forced = {}, set(), Counter(), Counter()
    minimum, plane, angle = np.inf, 0., 0.
    for row, code in load_cores():
        uid = row['core']
        t, rec = CoreTopology(code), entry(code)
        masks = rec['masks']
        assert list(t.optional) == rec['sites']
        assert len(t.optional) == int(row['original_contacts'])
        assert len(masks) == int(row['types']), uid
        frame, xyz, closed = solve(CoreTopology(code), rec)
        if closed:
            forced[closed, len(masks)] += 1
        audit(t, frame, xyz, masks)
        for mask, points in zip(masks, xyz, strict=True):
            full, (slack, p, a) = check_surface(t, points, mask)
            assert contract(full) == (code, mask.bit_count())
            assert full not in ids
            ids.add(full)
            minimum, plane, angle = min(minimum, slack), max(plane, p), max(angle, a)
        result[uid] = dict(masks=masks, perms=rec['group'], xyz=xyz.tolist())
        totals[int(row['shape'])] += len(masks)
        if len(result) % 100 == 0:
            print('Cores', len(result), 'types', len(ids), flush=True)
    assert len(result) == 684 and len(ids) == 1566
    assert totals == {8:819, 9:376, 10:230, 11:77, 12:40, 13:24}
    assert forced == {(2, 1):6, (2, 2):12}
    print('Cores', len(result), 'types', len(ids), 'by shape', dict(totals),
          'minimum slack', minimum, 'max plane residual', plane, 'max cosine error', angle)
    path.write_text(json.dumps(result, separators=(',', ':'), allow_nan=False))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--out', type=Path, default=DATA.parent / 'tmp/paths-real.json')
    export(cli.parse_args().out)
