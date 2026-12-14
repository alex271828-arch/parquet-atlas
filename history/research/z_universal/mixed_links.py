"""Necessary common-fold tests on an arbitrary marked sphere in the pass Z alphabet.

A chart box encloses all folds of a spherical vertex link simultaneously. Its
rays are indexed by actual edges; a vertex needs no distinguished pentagon.
A point on a closed cell boundary can use either cell containing that point.
"""
from functools import lru_cache
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'z_core_pilot'))
from eight_tri_links import Chart
from eight_collars_propagate import bits
from metric import face_records, geometry


@lru_cache(maxsize=256)
def chart_for(word, bins):
    return Chart(word, bins, bins)


def mask_for_boxes(boxes, covers, domain):
    return sum(1 << j for j in bits(domain) if boxes & covers[j])


def boxes_for_mask(covers, mask):
    boxes = 0
    for j in bits(mask):
        boxes |= covers[j]
    return boxes


def test(faces, bins=32):
    if bins < 2:
        raise ValueError('at least two fold cells are required')
    records = face_records(faces)
    hinges, _ = geometry._backend()
    label = {60:'3', 90:'4', 108:'5', 120:'6'}
    full = (1 << bins) - 1
    stars, domains = {}, {}
    for vertex, (edges, angles) in hinges.rings(records).items():
        if not 3 <= len(angles) <= 5 or not 2*max(angles) < sum(angles) < 360:
            return dict(status='excluded', stage='vertex angles', vertex=vertex)
        word = ''.join(label[a] for a in angles)
        start = min(range(len(word)), key=lambda j:word[j:] + word[:j])
        edges = edges[start:] + edges[:start]
        chart = chart_for(word[start:] + word[:start], bins)
        stars[vertex] = (edges, chart, {edge:j for j,edge in enumerate(edges)})
        domains.update((edge,full) for edge in edges)

    active = {}
    rounds = 0
    while True:
        rounds += 1
        changed = False
        for v, (edges, chart, _) in stars.items():
            boxes = (1 << chart.count) - 1
            for j,e in enumerate(edges):
                boxes &= boxes_for_mask(chart.cover[j], domains[e])
            if not boxes:
                return dict(status='excluded', stage='shared vertex folds', vertex=v, bins=bins, rounds=rounds)
            active[v] = boxes
            for j,e in enumerate(edges):
                kept = mask_for_boxes(boxes, chart.cover[j], domains[e])
                changed |= kept != domains[e]
                domains[e] = kept
        if not changed:
            break

    # All choices of a fold cell at the starting edge must fail before a
    # face is excluded. Consecutive cells have to occur in a common link box.
    for fi, face in enumerate(records):
        vs = face['vertices']
        edges = [tuple(sorted((v,vs[i-1]))) for i,v in enumerate(vs)]
        start = min(range(len(vs)), key=lambda j:domains[edges[j]].bit_count())
        for first in bits(domains[edges[start]]):
            possible = 1 << first
            for step in range(len(vs)):
                i = (start + step) % len(vs)
                v, a, b = vs[i], edges[i], edges[(i+1)%len(vs)]
                _, chart, slot = stars[v]
                boxes = active[v] & boxes_for_mask(chart.cover[slot[a]], possible)
                possible = mask_for_boxes(boxes,chart.cover[slot[b]],domains[b])
                if not possible:
                    break
            if possible & (1 << first):
                break
        else:
            return dict(status='excluded',stage='fold cycle around a face',face=fi,bins=bins,rounds=rounds)
    return dict(status='possible', bins=bins, rounds=rounds)
