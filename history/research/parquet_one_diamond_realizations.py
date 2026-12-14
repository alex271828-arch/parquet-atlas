"""Generate the metric representatives for the 4,185 one-diamond types.

Run python3.10 research/parquet_one_diamond_realizations.py in CRP. A record is
keyed by its canonical ordinary core ID. Each xyz row is one admitted mask
on that core, in CoreTopology.points order. Closed split endpoints coincide.
All masks have the same ordering as parquet_wheel_catalogue.entry.
"""
import argparse
import csv
import gzip
import json
from pathlib import Path

from parquet_pass_b_saturated_parents import remove_caps, unsaturate
from parquet_sixty_trivalent_sweep import fingerprint
from parquet_wheel_catalogue import DATA, entry, CoreTopology
from parquet_wheel_realizations import audit, coordinates, frames


def load_cores():
    src = DATA / 'parquet-atlas-remainder'
    with (src / 'ordinary-cores.csv').open() as stream:
        rows = [r for r in csv.DictReader(stream) if r['group'] == 'One diamond']
    assert len(rows) == len({r['core'] for r in rows}) == 446
    assert len({r['template'] for r in rows}) == 74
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
    result = {}
    minimum, maximum, count = float('inf'), 0, 0
    for row, code in load_cores():
        uid = row['core']
        t, rec = CoreTopology(code), entry(code)
        masks = rec['masks']
        assert list(t.optional) == rec['sites']
        assert len(masks) == int(row['types'])
        frame = frames(t)
        xyz = coordinates(t, frame, masks)
        slack, residual = audit(t, frame, xyz, masks)
        minimum = min(minimum, slack)
        maximum = max(maximum, residual)
        result[uid] = dict(masks=masks, perms=rec['group'], xyz=xyz.tolist())
        count += len(masks)
        if len(result) % 20 == 0:
            print('Cores', len(result), 'types', count, flush=True)
    assert len(result) == 446 and count == 4185
    print('Cores', len(result), 'types', count, 'minimum slack', minimum,
          'maximum plane residual', maximum)
    path.write_text(json.dumps(result, separators=(',', ':'), allow_nan=False))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--out', type=Path, default=DATA.parent / 'tmp/one-real.json')
    export(cli.parse_args().out)
