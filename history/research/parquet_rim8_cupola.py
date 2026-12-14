"""A closed quadrivalent octagonal rim from a beveled, augmented truncated cube."""
import json
from collections import Counter
from itertools import combinations
from pathlib import Path

from flint import ctx

from parquet_mixed_chains import REAL
from parquet_sixty_ncap_metrics import metric_witness
from parquet_sixty_ncap_witnesses import bevel, certify_case, platonic
from parquet_sixty_six_belts import reverse_arc
from parquet_sixty_pentagon_trivalent import FACE


def augmented_parent():
    coords, graph, polygons = platonic(8)
    one = REAL(1)
    a = REAL(2).sqrt() - one
    s = one - a
    points, ids = [], {}
    for v in sorted(graph):
        for w in sorted(graph[v]):
            ids[v, w] = len(points)
            points.append(tuple(p + s*(q-p)/2 for p, q in zip(coords[v], coords[w])))
    faces = [([ids[v, w] for w in sorted(graph[v])], (3,)*3) for v in sorted(graph)]
    for polygon in polygons:
        ring = [ids[v, w] for j, v in enumerate(polygon)
                for w in (polygon[j-1], polygon[(j+1) % len(polygon)])]
        if any(points[k][2] != one for k in ring):
            faces.append((ring, (8,)*8))
            continue
        top = []
        for xy in ((s,0), (0,s), (-s,0), (0,-s)):
            top.append(len(points))
            points.append((REAL(xy[0]), REAL(xy[1]), one+s))
        faces.append((top, (4,)*4))
        # The straight sides of the octagon carry triangles and its four
        # diagonal sides carry squares. Each base vertex has a unique
        # nearest top vertex, along its lateral edge of length 2a.
        nearest = {}
        for k in ring:
            nearest[k], = (t for t in top if
                            sum((p-q)**2 for p,q in zip(points[k],points[t])) == (2*a)**2)
        for k, l in zip(ring, ring[1:] + ring[:1]):
            panel = list(dict.fromkeys((k, l, nearest[l], nearest[k])))
            faces.append((panel, (len(panel),)*len(panel)))
    seed, = (i for i,p in enumerate(coords) if all(x == -one for x in p))
    neighbors = sorted(w for w in graph[seed] if coords[w][2] == -one)
    assert len(neighbors) == 2
    selected = [(ids[seed,w], ids[w,seed]) for w in neighbors]
    eligible = [(ids[v,w], ids[w,v]) for v in sorted(graph) for w in sorted(graph[v])
                if v < w and (coords[v][2] == -one or coords[w][2] == -one)]
    assert len(eligible) == 8
    return points, faces, selected, eligible


def marked_rim(faces, seed):
    edge_faces = {}
    for i, (vs, _) in enumerate(faces):
        for a, b in zip(vs, vs[1:]+vs[:1]):
            edge_faces.setdefault(frozenset((a,b)), set()).add(i)
    vs, word = faces[seed]
    k = word.index(3)
    vs = vs[k:] + vs[:k]
    paths = []
    for i in (0,2,4):
        a,b = vs[i], vs[(i+1)%len(vs)]
        panel, = edge_faces[frozenset((a,b))] - {seed}
        ring, word = faces[panel]
        assert word == (8,)*8
        j = ring.index(b)
        direction, = (d for d in (1,-1) if ring[(j+d)%8] == a)
        arc = [ring[(j+q*direction)%8] for q in range(8)]
        path = []
        for q in range(3,7):
            v, previous = arc[q], arc[q-1]
            j = panel
            state = []
            while True:
                j, = edge_faces[frozenset((v, previous))] - {j}
                if j == panel:
                    assert previous == arc[q+1]
                    break
                cycle, labels = faces[j]
                t = cycle.index(v)
                state.append(labels[t])
                previous, = {cycle[t-1], cycle[(t+1)%len(cycle)]} - {previous}
            path.append(tuple(state))
        paths.append(tuple(path))
    return min(tuple(paths), tuple(reverse_arc(p) for p in reversed(paths)))


def seed_facets(faces):
    return [i for i, (_,word) in enumerate(faces) if sorted(word) == sorted(FACE)]


def octagonal_arcs():
    data = Path(__file__).resolve().parents[1]/'output/parquet-sixty-six-belts.json'
    n8, = (r for r in json.loads(data.read_text())['closures_by_panel_size'] if r['n'] == 8)
    return [tuple(map(tuple, path)) for path in n8['oriented_free_arc_words']]


def edge_subsets(points, faces, eligible, arcs):
    # Exhaust the eight remnants meeting a lower corner of the cube. Every
    # old top triangle meets at most one eligible remnant and cannot become B.
    old_triangles = [set(ring) for ring, labels in faces if labels == (3,)*3]
    records = {}
    labelled = 0
    for count in range(2,9):
        for selection in combinations(eligible, count):
            endpoints = {v for edge in selection for v in edge}
            if not any(len(t & endpoints) == 2 for t in old_triangles):
                continue
            labelled += 1
            vs, fs = bevel(points, faces, selection)
            cert = certify_case(8, vs, fs)
            code = cert['unmarked_map_sha256']
            indices = set()
            for seed in seed_facets(fs):
                rim = marked_rim(fs, seed)
                assert any(len(state) == 3 for path in rim for state in path)
                indices.add(tuple(arcs.index(path)+1 for path in rim))
            if code in records:
                assert records[code]['rims'] == sorted(indices)
                assert records[code]['count_selected'] == count
                continue
            records[code] = {'count_selected': count, 'example_edges': selection,
                             'rims': sorted(indices)}
    all_rims = sorted({rim for rec in records.values() for rim in rec['rims']})
    return {'labelled_eligible_subsets': labelled, 'unmarked_closed_types': len(records),
            'by_number_of_bevels': dict(sorted(Counter(r['count_selected'] for r in records.values()).items())),
            'realized_rim_count': len(all_rims), 'realized_rim_indices': all_rims,
            'types': records}


def seed_metrics(points, faces, eligible):
    """Check all marked pairs before adding small bevels away from the seed."""
    pairs = []
    for ring, labels in faces:
        if labels != (3,)*3:
            continue
        meeting = [edge for edge in eligible if set(edge).intersection(ring)]
        for pair in combinations(meeting, 2):
            metric_witness(8, (points, faces, pair))
            pairs.append(pair)
    assert len(pairs) == 12
    return {'setback_domain': 'u > 0, v > 0, u + v < 1',
            'checked_marked_pairs': pairs}


def census(arcs=None):
    base_points, base_faces, selected, eligible = augmented_parent()
    points, faces = bevel(base_points, base_faces, selected)
    witness = certify_case(8, points, faces)
    seed, = seed_facets(faces)
    rim = marked_rim(faces, seed)
    if arcs is None:
        arcs = octagonal_arcs()
    assert any(len(state) == 3 for path in rim for state in path)
    degrees = Counter(v for ring, _ in faces for v in ring)
    witness.update({'construction': 'square cupola on the upper octagon, two bevels at a lower vertex',
                    'marked_rim': rim, 'one_based_arc_indices': [arcs.index(p)+1 for p in rim],
                    'vertex_degree_counts': dict(sorted(Counter(degrees.values()).items())),
                    'seed_metrics': seed_metrics(base_points, base_faces, eligible),
                    'augmented_family': edge_subsets(base_points, base_faces, eligible, arcs)})
    return witness


if __name__ == '__main__':
    with ctx.workprec(192):
        print(json.dumps(census(), indent=2))
