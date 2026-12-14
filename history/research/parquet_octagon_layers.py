"""Enumerate whole marked face words around an anchored octagon, with exact links."""
import json
from itertools import product
from pathlib import Path

from flint import ctx

from parquet_layer_belts import layer_cycle, layer_cycle_balls
from parquet_layer_links import outer_ring_ok, possible_outer_link
from parquet_layer_lengths import layer_lengths, tzttzt_witness
from parquet_octagon_anchored import FACE
from parquet_trivalent_panel_screen import flip_panel
from parquet_trivalent_survey import move_pattern, relabel

SOURCE = Path(__file__).resolve().parents[1] / 'output' / 'parquet-octagon-mixed-belts.json'


def stabilizer(belt):
    return tuple((k, d) for d in (1, -1) for k in range(len(belt))
                 if relabel(FACE, k, d) == FACE and move_pattern(belt, k, d) == belt)


def orbit(assignment, symmetries):
    panels, corners = assignment
    result = set()
    for k, d in symmetries:
        if d == 1:
            result.add((relabel(panels, k, d), relabel(corners, k, d)))
        else:
            edges = tuple(flip_panel(panels[(k-i-1) % len(panels)]) for i in range(len(panels)))
            vertices = tuple(w[:1]+w[:0:-1] for w in relabel(corners, k, d))
            result.add((edges, vertices))
    return result


def belt_assignments(belt):
    """Generate indexed assignments passing an outward-rounded link screen."""
    yield from linked_assignments(belt, *layer_cycle_balls(FACE, belt), possible_outer_link)


def linked_assignments(belt, edges, corners, spokes, check_link):
    """Generate indexed face words compatible at the outer ends of the spokes.

    The inputs are the rooted domains and folds returned by layer_cycle or
    layer_cycle_balls, possibly filtered by face type. check_link(labels, folds)
    tests each open chain of incident sectors. A pyramid of three to five
    triangles is passed through for the separate closed-apex test in outer_ring_ok.
    """
    if not (len(belt) == len(edges) == len(corners) == len(spokes)):
        raise ValueError("expected edge and corner domains and a pair of folds per vertex")
    if any(not domain for domain in corners):
        return
    # Store the cosine of the spoke immediately preceding each panel.
    slots, domains, folds = [], [], []
    for i, state in enumerate(belt):
        if len(state) == 3:
            slots.append(('corner', i))
            domains.append(corners[i])
            folds.append(spokes[i][0])
        slots.append(('edge', i))
        domains.append(edges[i])
        folds.append(spokes[i][1])

    size = len(slots)
    # An edge-face triangle identifies the outer ends of its two spokes.
    # A corner-only triangle has a genuine edge between those ends.
    triangle = (3, 3, 3)
    choices = []
    for (kind, _), domain in zip(slots, domains):
        if not domain:
            return
        if kind == 'edge' and triangle in domain:
            others = tuple(w for w in domain if w != triangle)
            # None marks coincident spoke ends. Only add a second branch when
            # there is an actual nontriangular panel available at this edge.
            choices.append((None, others) if others else (None,))
        else:
            choices.append((domain,))

    checked = {}
    def joins(i, j, a, b):
        key = i, j, a, b
        if key not in checked:
            steps = (j-i) % size or size
            labels = (a,) + (3,)*(steps-1) + (b,)
            cosines = tuple(folds[(i+t) % size] for t in range(1, steps+1))
            checked[key] = check_link(labels, cosines)
        return checked[key]

    def before(i, w):
        return w[-1] if slots[i][0] == 'edge' else w[1]

    def after(i, w):
        return w[2] if slots[i][0] == 'edge' else w[-1]

    for branch in product(*choices):
        active = [i for i, domain in enumerate(branch) if domain is not None]
        if not active:
            # All panels meet at one vertex. Six equilateral triangles already
            # consume its entire angle budget.
            if size < 6:
                yield (triangle,) * size, ((),) * size
            continue
        transitions = {}
        for i, j in zip(active, active[1:]+active[:1]):
            left = {after(i,w) for w in branch[i]}
            right = {before(j,w) for w in branch[j]}
            pairs = {(a,b) for a,b in product(left,right) if joins(i,j,a,b)}
            if not pairs:
                break
            transitions[i,j] = pairs
        else:
            pivot = min(range(len(active)), key=lambda k: len(branch[active[k]]))
            order = active[pivot:]+active[:pivot]
            path = [triangle]*size

            def walk(depth):
                if depth == len(order):
                    i,j = order[-1],order[0]
                    if (after(i,path[i]),before(j,path[j])) in transitions[i,j]:
                        panel_words, corner_words = [()] * len(belt), [()] * len(belt)
                        for (kind, index), word in zip(slots, path):
                            (panel_words if kind == 'edge' else corner_words)[index] = word
                        yield tuple(panel_words), tuple(corner_words)
                    return
                j = order[depth]
                i = order[depth-1]
                for word in branch[j]:
                    if depth and (after(i,path[i]),before(j,word)) not in transitions[i,j]:
                        continue
                    path[j] = word
                    yield from walk(depth+1)
            yield from walk(0)


def enumerate_belt(belt):
    group = stabilizer(belt)
    representatives = {}
    indexed = 0
    for assignment in belt_assignments(belt):
        indexed += 1
        images = orbit(assignment, group)
        canonical = min(images)
        representatives[canonical] = len(images)
    assert indexed == sum(representatives.values())
    exact = []
    if representatives:
        _, _, spokes = layer_cycle(FACE, belt)
        exact = [p for p in sorted(representatives) if outer_ring_ok(*p, spokes)]
    survivors = [p for p in exact if layer_lengths(FACE, *p)]
    return {
        'corner_states': belt, 'stabilizer_order': len(group),
        'after_interval_screen_indexed': indexed,
        'after_outer_links_indexed': sum(representatives[p] for p in exact),
        'after_outer_links_up_to_symmetry': len(exact),
        'after_positive_lengths_up_to_symmetry': len(survivors),
        'survivors': [dict(edge_words=e, corner_words=c) for e,c in survivors],
    }


def regression_checks(rows):
    from parquet_octagon_third_links import BELT as third_belt
    from parquet_trivalent_panel_screen import screen

    # Test the generic link evaluator on all 100 indexed inputs to the old
    # third-belt check, independently of pruning during enumeration.
    indexed = screen(FACE, third_belt)['surviving_assignments']
    empty = ((),)*len(FACE)
    group = stabilizer(third_belt)
    candidates = {min(orbit((p, empty), group)) for p in indexed}
    assert len(indexed) == 100 and len(candidates) == 34
    assert all(layer_lengths(FACE, *p) for p in candidates)
    _, _, spokes = layer_cycle(FACE, third_belt)
    assert not any(outer_ring_ok(p, empty, spokes) for p in indexed)
    assert not enumerate_belt(third_belt)['survivors']

    known, = (row for row in rows if row['known_TZTTZT_octagonal_face'])
    expected = min(orbit(tzttzt_witness(), stabilizer(known['corner_states'])))
    assert any((p['edge_words'], p['corner_words']) == expected for p in known['survivors'])
    return {'trivalent_control': {'indexed_before_outer_links': len(indexed),
                                  'positive_length_classes': len(candidates),
                                  'after_outer_links': 0},
            'TZTTZT': {'belt_index': known['belt_index'],
                       'recovered_certified_assignment': True,
                       'edge_words': expected[0], 'corner_words': expected[1]}}


def census():
    source = json.loads(SOURCE.read_text())
    assert tuple(source['face']) == FACE
    rows = []
    with ctx.workprec(192):
        for i, entry in enumerate(source['belts'], 1):
            belt = tuple(map(tuple, entry['corner_states']))
            if not any(len(s) == 2 for s in belt):
                continue
            row = enumerate_belt(belt)
            row.update(belt_index=i, known_TZTTZT_octagonal_face=entry['known_TZTTZT_octagonal_face'])
            rows.append(row)
        assert len(rows) == 49
        controls = regression_checks(rows)
    return {'seed': FACE, 'numbering': 'One-based belt order in '+SOURCE.name,
            'scope': 'Assignments of marked words to whole incident faces, modulo the '
                     'stabilizer of the marked belt. Each forced outer spoke endpoint admits '
                     'a convex spherical link, and all face closure equations admit simultaneous '
                     'positive edge lengths. Outer links are tested individually. An actual parquet '
                     'dissection, compatibility along the exposed rim, and global polyhedron '
                     'closure require additional evidence.',
            'checks': controls,
            'belts_with_survivors': sum(bool(r['survivors']) for r in rows),
            'total_after_outer_links': sum(r['after_outer_links_up_to_symmetry'] for r in rows),
            'total_after_positive_lengths': sum(len(r['survivors']) for r in rows),
            'belts': rows}


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rim', action='store_true',
                        help='check exposed rims on belts 2, 3, 34, 41, 42 and 44')
    if parser.parse_args().rim:
        from parquet_octagon_rim import census as rim_census
        print(json.dumps(rim_census(), indent=2))
    else:
        print(json.dumps(census(), indent=2))
