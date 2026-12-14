"""Angular belts with degrees three and four on (4,12,12,4,12,6,12)."""
from collections import Counter
from functools import cache
import json

from flint import ctx

from parquet_belt_analysis import analyze_document
from parquet_face_domains import FACES, canonical_face, get_catalogue, relabel
from parquet_hp_window import quad_domain
from parquet_k_belts import FACE as K, RETIRED as BEFORE_K, Q, anchored_roof, intersect, transfer_image
from parquet_layer_belts import layer_spokes
from parquet_mixed_chains import REAL
from parquet_pentagon_bounds import corner_states, incoming_folds, overlap
from parquet_trivalent_survey import move_pattern

FACE = (4, 12, 12, 4, 12, 6, 12)
RETIRED = BEFORE_K | {canonical_face(K)}


def check_bound():
    # Every edge of the seed meets a 150-degree vertex. No label at such
    # a vertex can reach 12, by the 60-degree minimum and positive defect.
    assert all(12 in pair for pair in zip(FACE, FACE[1:] + FACE[:1]))
    assert all(max(w) <= 12 for w in FACES if canonical_face(w) not in RETIRED)
    # A larger label must therefore be constant and cannot follow a seed
    # edge. In a corner-only face it would have two other nonseed sectors,
    # already exceeding a full turn at the smallest seed angle (90 degrees).


def candidates(include_fives=False):
    """Cyclic star lists after adjacent label and common edge-fold tests."""
    group = [(i, d) for i in range(len(FACE)) for d in (1, -1)
             if relabel(FACE, i, d) == FACE]
    assert group == [(0, 1), (3, -1)]
    catalogue = get_catalogue(RETIRED)
    state = {f: tuple(s for s in corner_states(f) if include_fives or len(s) < 4)
             for f in set(FACE)}
    joins = []
    for f, g in zip(FACE, FACE[1:]+FACE[:1]):
        joins.append({s: [t for t in state[g] if catalogue.admits_edge(s[-1],t[0]) and
                          overlap(incoming_folds(f,s[::-1]),incoming_folds(g,t))]
                      for s in state[f]})

    def extend(path):
        nxt = joins[len(path)-1][path[-1]]
        if len(path) == len(FACE):
            if path[0] in nxt and path <= move_pattern(path,3,-1):
                yield path
        else:
            for s in nxt:
                yield from extend(path+(s,))

    for s in state[4]:
        yield from extend((s,))


def check_center():
    """Two quadrivalent 150-degree corners cannot surround a quadrivalent 120."""
    cat = get_catalogue(RETIRED)
    assert [s for s in corner_states(12) if len(s)>2] == [Q]
    eave = quad_domain(12,Q)
    possibilities = [s for s in corner_states(6) if len(s)==3 and
                     cat.admits_edge(3,s[0]) and cat.admits_edge(s[-1],3)]
    assert possibilities == [(3,m,3) for m in (3,4,5)]
    for s in possibilities:
        window = intersect(eave,quad_domain(6,s))
        assert REAL.lt(*window)
        _, upper = transfer_image(6,s,window)
        assert upper == eave[0] if s==Q else REAL.lt(upper,eave[0])


@cache
def central_folds(states):
    """Both folds exposed by the 12--6--12 window, or None on incompatibility."""
    path = tuple(zip(FACE[4:7], states))
    if all(len(s) == 3 for s in states):
        # The three quadrilaterals are excluded by check_center().
        return None
    try:
        return anchored_roof(path)
    except ValueError:
        return None


def census():
    check_bound()
    check_center()
    edgewise = Counter()
    center_counts = Counter()
    rows = []
    for belt in candidates():
        degrees = {len(s)+1 for s in belt}
        category = {(3,): 'all_trivalent', (3,4): 'mixed', (4,): 'all_quadrivalent'}[tuple(sorted(degrees))]
        edgewise[category] += 1
        states = belt[4:7]
        if central_folds(states) is None:
            continue
        center_counts[states] += 1
        try:
            layer_spokes(FACE, belt, exact=True)
        except ValueError:
            continue
        report = analyze_document({'seed': FACE, 'corner_states': belt, 'excluded_face_words': RETIRED})
        keys = ('raw_after_exclusions', 'after_outer_links', 'after_positive_lengths', 'survivors')
        rows.append(dict(index=len(rows)+1, corner_states=belt, **{k:report[k] for k in keys}))
    assert edgewise == {'all_trivalent':1, 'mixed':660, 'all_quadrivalent':18}
    assert center_counts == {((4,4),(4,4),(4,4)): 8, ((6,3),Q,(3,6)): 39,
                             ((4,5),(5,5),(5,4)): 8}
    assert [row['corner_states'] for row in rows] == [((4,4),)*7]
    assert rows[0]['survivors'] == [{'edge_words': ((4,)*4,)*7, 'corner_words': ((),)*7}]
    return {'seed': FACE, 'excluded_face_words': sorted(RETIRED), 'maximum_seed_label': 12,
            'edgewise_degree_three_four': dict(edgewise),
            'after_center_folds': [{'states': s, 'belts': n} for s,n in center_counts.items()],
            'compatible_anchored': len(rows),
            'compatible_all_quadrivalent': 0, 'belts': rows}


if __name__ == '__main__':
    with ctx.workprec(192):
        print(json.dumps(census(), indent=2))
