"""Rebuild and verify the 38 cycle types from the census inverse recipes.

Run python3.10 research/parquet_cycle_mesh.py from CRP. Output is keyed by
census uid, in the reconstructed core's CoreTopology.points and .faces order.
"""
import csv
import gzip
import json
from collections import Counter

import numpy as np

from parquet_empty_nonframe import make_model, verify
from parquet_pass_b_saturated_parents import remove_caps, unsaturate
from parquet_rim10_search_topology import map_code
from parquet_sixty_trivalent_sweep import DATA, fingerprint
from parquet_wheel_catalogue import CoreTopology


def load_cores():
    src = DATA / 'parquet-atlas-remainder'
    with (src / 'ordinary-cores.csv').open() as stream:
        rows = {r['core']: r for r in csv.DictReader(stream) if r['shape'] in ('18', '19')}
    with (src / 'later-cases.csv').open() as stream:
        cases = [r for r in csv.DictReader(stream) if r['shape'] in ('18', '19')]
    assert len(cases) == len(rows) == 38
    assert Counter(r['uid'] for r in cases) == Counter(rows.keys())
    assert Counter(r['shape'] for r in cases) == {'18': 37, '19': 1}
    assert len({r['template'] for r in cases}) == 9
    with gzip.open(src / 'templates-and-inverses.json.gz', 'rt') as stream:
        archive = json.load(stream)
    for case in cases:
        uid = case['uid']
        assert uid == case['core'] and int(case['opened_sites']) == 0
        row = rows[uid]
        assert row['types'] == '1' and row['original_contacts'] == '0'
        template, steps = archive['from_template_to_core'][uid]
        code = tuple(map(tuple, archive['templates'][template]))
        assert template == row['template'] == case['template'] == fingerprint(code)
        assert int(row['template_contacts']) == (4 if case['shape'] == '18' else 8)
        for step in steps:
            code = unsaturate(code, step['open_pairs'])
            if step['remove_cap_faces']:
                code, _ = remove_caps(CoreTopology(code), step['remove_cap_faces'])
        assert fingerprint(code) == uid
        yield uid, code


def export(path):
    result = {}
    errors = []
    for uid, code in load_cores():
        t = CoreTopology(code)
        assert not t.optional
        model = make_model(t)
        errors.append(verify(model))
        assert code == map_code(model['f'], None)
        faces, angles = zip(*model['f'])
        result[uid] = dict(vertices=model['v'], faces=faces, angles=angles)
    assert len(result) == 38
    slack, plane, angle = np.asarray(errors).T
    print('Cycle types', len(result), 'minimum slack', min(slack),
          'max plane error', max(plane), 'max cosine error', max(angle))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(result, separators=(',', ':'), allow_nan=False))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    export(DATA.parent / 'tmp/cycle-mesh.json')
