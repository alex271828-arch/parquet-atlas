"""Exact proper-isometry quotient; retain the original complete metric bank."""
import hashlib
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from proper_orbits import automorphisms, proper_orbits
from reference import normalized

EQUIVALENCE = 'Unlabelled prescribed-face bodies up to rotations and translations; distinct mirror images separate.'


def publish_classes(source, directory, result):
    if not result['global_search_complete']:
        return result
    bank = directory / result['realizations_file']
    data = bank.read_bytes()
    listing = json.loads(data)
    labels, faces = normalized(json.loads(source.read_bytes()))
    orbits = proper_orbits(faces, listing, automorphisms(faces), representatives_only=True)
    classes = []
    for orbit in orbits:
        for item in orbit['classes']:
            classes.append(dict(item, coordinate_transform=(
                [[-1,0,0],[0,1,0],[0,0,1]] if item['representative_pose']=='mirror'
                else [[1,0,0],[0,1,0],[0,0,1]])))
    output = dict(equivalence=EQUIVALENCE, count_is_complete=True,
                  source_realizations_file=result['realizations_file'],
                  source_sha256=hashlib.sha256(data).hexdigest(),
                  representation='Apply coordinate_transform to the exact coordinates of representative_solver_id in the source bank.',
                  realizations=classes, orbits=orbits)
    target = directory/'proper-realizations.json'
    encoded=(json.dumps(output, indent=2)+'\n').encode()
    if not target.exists() or target.read_bytes()!=encoded:
        tmp = target.with_suffix('.tmp')
        tmp.write_bytes(encoded); tmp.replace(target)
    return dict(result, equivalence=EQUIVALENCE, labeled_metric_count=result['accepted_count'],
                labeled_realizations_file=result['realizations_file'],
                realizations_file=target.name, realizations_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),
                accepted_count=len(classes), found_count=len(classes))
