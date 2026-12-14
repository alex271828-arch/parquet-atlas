"""Classify the 49 recorded residual founders and test repairs by face diagonals.

The 807 target types are outside the fourteen-normal box family and have no
face angle label larger than six.  The founders are labelled spherical maps.
A contradictory trivalent edge or a contradictory cycle of fixed hinges
obstructs a convex realization of a founder, but may disappear under a move.
"""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, product
import json

from flint import ctx

from parquet_pass_b_cap_parents import polygons
from parquet_pass_b_empty_constructions import (
    OUT, empty_targets, minimum_cover, read_gz, reductions,
)
from parquet_pass_b_empty_decagons import face_word, fixed_frames_agree
from parquet_pass_b_pentagon_contacts import fixed_edge_folds, trihedral
from parquet_rim10_search_topology import map_code
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_trivalent_sweep import fingerprint


def cohort():
    codes = read_gz(OUT / 'residual-core-codes.json.gz')
    boxes = read_gz(OUT / 'empty-box-corner-witnesses.json.gz')
    return {u for u in empty_targets() - boxes.keys() if max(d[0] for d in codes[u]) <= 6}


def founder_cover(targets):
    founders, parents = reductions()

    @cache
    def terminals(key):
        if key not in parents:
            return frozenset((key,))
        return frozenset().union(*(terminals(p) for p in parents[key]))

    rows = {u: terminals(u) for u in targets}
    cover, proof = minimum_cover(rows)
    reachable = {k: {u for u in targets if k in rows[u]} for k in cover}
    order = sorted(cover, key=lambda k: (-len(reachable[k]), k))
    assigned = defaultdict(set)
    seen = set()
    for k in order:
        assigned[k] = reachable[k] - seen
        seen.update(reachable[k])
    assert seen == targets
    return {k: founders[k] for k in order}, reachable, assigned, proof


def category(t):
    if 10 in t.label:
        return 'decagonal'
    if 5 in t.label:
        return 'pentagonal'
    if all(len(set(t.label[d] for d in f)) == 1 for f in t.faces):
        return 'equiangular'
    return 'mixed 3,4,6'


def bad_edges(t):
    at = {}
    for s in t.stars:
        if len(s) == 3:
            for i, d in enumerate(s):
                at[d] = trihedral(t.label[d], t.label[s[(i+1) % 3]], t.label[s[i-1]])
    return [(t.vid[d], t.vid[e]) for d, e in enumerate(t.twin)
            if d < e and d in at and e in at and not at[d].overlaps(at[e])]


def dissections(ring, word):
    """One chord consumes its two 120-degree corners. The children are terminal."""
    ring, word = tuple(ring), tuple(word)
    yield (), [(ring, word)]
    for i, j in combinations(range(len(ring)), 2):
        if word[i] != 6 or word[j] != 6:
            continue
        a = (3,) + word[i+1:j] + (3,)
        b = (3,) + word[j+1:] + word[:i] + (3,)
        if min(len(a), len(b)) < 3 or any(sum(Fraction(1, n) for n in w) != 1 for w in (a, b)):
            continue
        yield (ring[i], ring[j]), [(ring[i:j+1], a), (ring[j:]+ring[:i+1], b)]


def diagonal_test(code, conflicts):
    t = CoreTopology(code)
    menus = [list(dissections(r, w)) for r, w in polygons(t)]
    assignments = covered = singles = 0
    tested, survivors, single_codes, matched_singles = set(), set(), set(), set()
    for choice in product(*menus):
        assignments += 1
        hit = {v for ends, _ in choice for v in ends}
        is_single = sum(bool(ends) for ends, _ in choice) == 1
        if is_single:
            singles += 1
        covered_all = all(u in hit or v in hit for u, v in conflicts)
        if covered_all:
            covered += 1
        child = map_code([p for _, pieces in choice for p in pieces], None)
        key = fingerprint(child)
        if is_single:
            single_codes.add(key)
        if key not in tested:
            # Validate the cover characterization on the full reconstructed map.
            assert covered_all == fixed_edge_folds(child)
            if covered_all and fixed_frames_agree(CoreTopology(child)):
                survivors.add(key)
            tested.add(key)
        if is_single and key in survivors:
            matched_singles.add(key)
    return assignments, covered, len(single_codes), singles, matched_singles, survivors


def right_prism_caps(targets):
    """Recognize standalone square-pyramid attachments to the right B prism.

    In order after the acute corner, write the base sides as
    (x+z,y,z,x,y+z), with x,y,z positive. Two selected sides must
    have equal length. Adjacent pyramids require the acute corner between
    them, since each inclines by arccos(1/sqrt(3)) from its square base.
    These conditions leave just the two doubletons below; the three single
    choices are the reflection orbits, and the empty set gives the prism.
    """
    masks = ((), (0,), (1,), (2,), (0, 4), (1, 3))
    results = {}
    for mask in masks:
        word = (3, 6, 6, 6, 6)
        faces = [(tuple(range(5)), word), (tuple(range(5, 10)), word)]
        for i in range(5):
            j = (i+1) % 5
            rim = (i, j, j+5, i+5)
            if i in mask:
                for a, b in zip(rim, rim[1:]+rim[:1]):
                    faces.append(((a, b, 10+i), (3,)*3))
            else:
                faces.append((rim, (4,)*4))
        results[str(mask)] = fingerprint(map_code(faces, None))
    assert len(set(results.values()) & targets) == len(masks)
    return results


def terminal_pentagons(targets):
    """Pentagon clipping among the cores outside the cap and frame families."""
    from parquet_pass_b_small_caps import parents as cap_parents
    from parquet_pass_b_small_links import dispatch
    from parquet_pass_b_small_lengths import positive_lengths
    from parquet_pass_b_empty_decagons import tip_choices
    from parquet_pass_b_vertex_parents import simple_pass
    codes = read_gz(OUT / 'residual-core-codes.json.gz')
    frames = read_gz(OUT / 'empty-reflected-cube-witnesses.json.gz')
    outside = {k for k in targets - frames.keys() if not cap_parents(codes[k])}
    wanted = {k for k in outside if 5 in {d[0] for d in codes[k]}}
    expected = defaultdict(set)
    clip_counts = Counter()
    for k in wanted:
        parent, recipe = simple_pass(tuple(map(tuple, codes[k])), (5,))
        expected[parent].add(k)
        clip_counts[len(recipe['tips']) if recipe else 0] += 1
    test = dispatch()
    generated = set()
    raw = tested = link = 0
    feasibility = {}
    for parent, family in expected.items():
        accepted = set()
        for c in tip_choices(parent):
            raw += 1
            t = CoreTopology(c)
            if t.optional or not any(face_word(t, f) == (3, 6, 6, 6, 6) for f in t.faces):
                continue
            tested += 1
            if c not in feasibility:
                angular = test(c) in ('all folds determined', 'some free folds')
                feasibility[c] = angular, angular and positive_lengths(t)
            angular, feasible = feasibility[c]
            link += angular
            if feasible:
                accepted.add(fingerprint(c))
        assert family <= accepted
        generated.update(accepted)
    assert (len(outside), len(wanted), len(expected), len(generated)) == (84, 62, 56, 83)
    assert generated <= targets and (generated & outside) == wanted
    return dict(wanted=len(wanted), parents=len(expected), actual_clips=dict(sorted(clip_counts.items())),
                independent_subsets=raw, with_B_and_no_sites=tested, angularly_accepted=link,
                distinct_outputs=len(generated), already_covered=len(generated-wanted))


def run(diagonals):
    ctx.prec = 128
    targets = cohort()
    founders, reachable, assigned, proof = founder_cover(targets)
    categories = defaultdict(list)
    defects = defaultdict(list)
    tables = []
    passed = set()
    counts = Counter()
    for k, code in founders.items():
        t = CoreTopology(code)
        family = category(t)
        conflicts = bad_edges(t)
        defect = ('inconsistent edge' if conflicts else 'inconsistent cycle'
                  if not fixed_frames_agree(t) else 'passes both')
        categories[family].append(k)
        defects[defect].append(k)
        facets = Counter(','.join(map(str, face_word(t, f))) for f in t.faces)
        row = dict(founder=k, family=family, facet_words=facets, reachable=len(reachable[k]),
                   assigned=len(assigned[k]), angular_test=defect, inconsistent_edges=conflicts)
        if diagonals:
            a, h, ns, ni, single, survivors = diagonal_test(code, conflicts)
            counts.update(indexed_assignments=a, covered_assignments=h)
            passed.update(survivors)
            row.update(indexed_assignments=a, indexed_covering_assignments=h,
                       indexed_single_chords=ni, single_chord_maps=ns,
                       surviving_single_chord_maps=sorted(single), passing_diagonal_maps=len(survivors))
        tables.append(row)

    def grouped(groups):
        return {g: dict(founders=len(keys), reachable=len(set.union(*(reachable[k] for k in keys))),
                        assigned=sum(len(assigned[k]) for k in keys)) for g, keys in groups.items()}

    result = dict(targets=len(targets), minimum_founders=len(founders),
                  forced=proof['forced'], categories=grouped(categories),
                  angular_tests=grouped(defects), right_prism_caps=right_prism_caps(targets),
                  founders=tables)
    assert (len(targets), len(founders)) == (807, 49)
    if diagonals:
        result['diagonals'] = dict(**counts, distinct_angular_survivors=len(passed),
                                   surviving_target_maps=len(passed & targets))
        assert (counts['indexed_assignments'], counts['covered_assignments'],
                len(passed), len(passed & targets)) == (6146, 4952, 3002, 11)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--details', action='store_true', help='include one record per founder')
    parser.add_argument('--diagonals', action='store_true', help='test every simultaneous diagonal choice')
    parser.add_argument('--pentagons', action='store_true', help='verify cuts on the last 62 pentagonal maps')
    args = parser.parse_args()
    result = run(args.diagonals)
    if args.pentagons:
        result['terminal_pentagons'] = terminal_pentagons(cohort())
    if not args.details:
        result.pop('founders')
    print(json.dumps(result, indent=2))
