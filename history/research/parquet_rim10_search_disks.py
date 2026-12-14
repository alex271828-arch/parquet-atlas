"""Construct forced first-layer disks on a surviving decagonal angular rim.

On rim (17,17,17), each UQU strip has two admissible full
word assignments. The two rectangular bridges and the acute bridge have
forced words. Reflection exchanges the first and third strip and leaves
each individual assignment invariant, reducing eight oriented triples to
six. The construction reads the local fold census only.
"""
import json
from functools import lru_cache
from pathlib import Path

from flint import ctx

from parquet_rim10_family_layers import joined_layers, read_assignments, reflect_layer
from parquet_rim8_boundary import oriented_disk
from parquet_rim8_frames import face_frames
from parquet_rim8_lengths import disk_topology, identify, patch


ROOT = Path(__file__).resolve().parents[1]
RIM = (17,17,17)


def rim_case_outcomes(rim):
    """Yield ((strip IDs, bridge words), disk, issue) in census order.

    B is facet zero. Quotient by reversal only when it preserves this angular
    rim. Every tangent direction is forced by consecutive face angles and
    transported folds. Repeated faces and tangent rays have mandated joins.
    An unsupported initial gluing has disk=None and a diagnostic. Its
    failure leaves the other layers available for independent searches.
    """
    data = json.loads((ROOT/'output/parquet-rim10-arc-table.json').read_text())
    record = data['joined_rims']
    seed_record = next((row for row in record['admitted_rims'] if tuple(row['rim']) == rim),None)
    if seed_record is None:
        raise ValueError(f"Expected a canonical rim from the joined census, got {rim}")
    data['joined_rims'] = dict(record,admitted_rims=[seed_record])
    joined = joined_layers(data)
    arcs = [data['orientations'][i-1] for i in rim]
    if tuple(arc['reverse_id'] for arc in reversed(arcs)) == rim:
        _, reflections = read_assignments(data)
        reflected = {reflect_layer(layer,reflections) for layer in joined}
        assert reflected == joined
        reduced = {min(layer,reflect_layer(layer,reflections)) for layer in joined}
    else:
        reduced = joined
    assert reduced
    paths = tuple(tuple(map(tuple,arc['path'])) for arc in arcs)
    with ctx.workprec(192):
        frames = face_frames(paths,10)
    for strips,bridges in sorted(reduced):
        indices = tuple(i for _,i in strips)
        with ctx.workprec(192):
            disk, issue = _initial_disk(paths, frames, arcs, indices, bridges)
        yield (indices,bridges), disk, issue


def _initial_disk(paths, frames, arcs, indices, bridges):
    intervals, corners = [], []
    for arc,index,bridge in zip(arcs,indices,bridges,strict=True):
        choice = arc['assignments'][index-1]
        intervals.extend(map(tuple,choice['edge_words']))
        intervals.append(bridge)
        corners.extend(map(tuple,choice['corner_words']))
    faces,joins = patch(paths,intervals,panel_size=10,corner_words=corners)
    model = identify(faces,joins,enforce=True)
    if model is None:
        return None, "Unresolved initial seam identification"
    try:
        disk = oriented_disk(model,frames,join_coincident_rays=True)
    except ValueError as e:
        return None, f"Unresolved initial framed disk: {e}"
    if not disk_topology([ring for ring,*_ in disk]):
        return None, "Unresolved initial boundary topology"
    assert disk[0][1] == (3,6,6,6,6)
    return disk, None


@lru_cache(maxsize=1)
def rim_cases(rim):
    """Return all first-layer disks. Raise if any initial gluing is unsupported."""
    cases = []
    for key, disk, issue in rim_case_outcomes(rim):
        if issue is not None:
            raise ValueError(f"{issue} on {(rim, *key)}")
        cases.append((key,disk))
    return tuple(cases)

