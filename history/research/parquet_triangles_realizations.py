"""Realize all 218 types whose completed contact graph has a single triangle.

Run python3.10 research/parquet_triangles_realizations.py from CRP. Masks,
site permutations and XYZ in CoreTopology.points order match the Paths index.
Every opening is checked by reconstructing the surface and contracting all
its ordinary edges back to the exact registered core.
"""
import argparse
from collections import Counter
import csv
import gzip
import json
from pathlib import Path

from parquet_pass_b_saturated_parents import remove_caps, unsaturate
from parquet_paths_realizations import check_surface, solve
from parquet_sixty_q27_contract_maps import contract
from parquet_sixty_trivalent_sweep import fingerprint
from parquet_wheel_catalogue import DATA, CoreTopology, entry
from parquet_wheel_realizations import audit


def load_cores():
    src = DATA / 'parquet-atlas-remainder'
    with (src / 'ordinary-cores.csv').open() as stream:
        rows = [r for r in csv.DictReader(stream) if r['group'] == 'Triangle']
    assert len(rows) == len({r['core'] for r in rows}) == 38
    assert len({r['template'] for r in rows}) == 10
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


def export(path):
    result, ids, totals = {}, set(), Counter()
    minimum, plane, angle = float('inf'), 0., 0.
    for row, code in load_cores():
        uid = row['core']
        t, rec = CoreTopology(code), entry(code)
        masks = rec['masks']
        assert list(t.optional) == rec['sites']
        assert len(t.optional) == int(row['original_contacts'])
        assert len(masks) == int(row['types']), uid
        frame, xyz, closed = solve(CoreTopology(code), rec)
        assert not closed  # Every surviving contact opens in at least one labelled state.
        audit(t, frame, xyz, masks)
        for mask, points in zip(masks, xyz, strict=True):
            full, (slack, p, a) = check_surface(t, points, mask)
            assert contract(full) == (code, mask.bit_count())
            assert full not in ids
            ids.add(full)
            minimum, plane, angle = min(minimum, slack), max(plane, p), max(angle, a)
        result[uid] = dict(masks=masks, perms=rec['group'], xyz=xyz.tolist())
        totals[int(row['shape'])] += len(masks)
    assert len(result) == 38 and len(ids) == 218
    assert totals == {14:112, 15:46, 16:44, 17:16}
    print('Cores', len(result), 'types', len(ids), 'by shape', dict(totals),
          'minimum slack', minimum, 'max plane residual', plane, 'max cosine error', angle)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result, separators=(',', ':'), allow_nan=False))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--out', type=Path, default=DATA.parent / 'tmp/triangles-real.json')
    export(cli.parse_args().out)
