"""Rooted controls for a change of gluing order after the Q27 seven-face patch.

Run with python3.10. Frozen decagon-bridge maps supply a target only for replay.
Blind controls exhaust both orders from the very same partial state, allowing
all face words up to its facet ceiling. Full oriented rooted codes and their
multiplicities are compared before forgetting the marking or reflection.
"""
from collections import Counter
from functools import partial
import gzip
from hashlib import sha256
from itertools import chain
import json
from pathlib import Path
import unittest

from parquet_rim10_search_topology import _traversal
from parquet_sixty_q27_core_generator import (
    _apply, _face_cycle, _layout, _pivot, closed, initial, root_triangles,
)
from parquet_sixty_q27_core_search import MAX_FACES, menu
from parquet_sixty_q27_three_triangle_search import all_children, frames_ok
from parquet_sixty_q27_three_triangle_rim_filter import rim_ok
from parquet_sixty_q27_three_triangle_rim_filter_control import recorded_cores, seed_state


def old_choice(state, choices, ceiling):
    dart, _ = _pivot(state)
    return dart, ((action, child) for action, child in all_children(state, choices, ceiling)
                  if rim_ok(child))


def oriented_markings(code):
    labels, following, twin = map(tuple, zip(*code))
    previous = [0] * len(code)
    for d, nxt in enumerate(following):
        previous[nxt] = d
    reflected = tuple(following[twin[previous[d]]] for d in range(len(code)))
    for face in root_triangles(code):
        across = [following[twin[following[twin[d]]]] for d in face]
        if all(len(_face_cycle(following, d)) == 3 for d in across):
            for nxt, opp in ((following, twin), (previous, reflected)):
                for root in face:
                    yield labels, nxt, opp, root


def replay(marking, choose, ceiling):
    labels, following, twin, root = marking
    indexed = _face_cycle(following, root)
    inverse = {d: i for i, d in enumerate(indexed)}
    state = initial()
    seed = seed_state()
    choices = menu(ceiling, 60)
    suffix = []
    for _ in range(len(labels) // 2):
        if len(suffix) or state == seed:
            suffix.append(state)
            assert rim_ok(state) and frames_ok(state)
            dart, moves = choose(state, choices, ceiling)
        else:
            dart, _ = _pivot(state)
            moves = None
        t = twin[indexed[dart]]
        if t in inverse:
            action = ('pair', inverse[t])
        else:
            ring = _face_cycle(following, t)
            assert not any(d in inverse for d in ring)
            action = ('face', tuple(labels[d] for d in ring))
            inverse.update((d, len(indexed) + j) for j, d in enumerate(ring))
            indexed.extend(ring)
        if moves is None:
            state = _apply(state, action)
        else:
            state, = [child for candidate, child in moves if candidate == action]
    assert suffix and closed(state) and frames_ok(state) and rim_ok(state)
    assert rooted_code(state) == _traversal(labels, following, twin, root, None)
    return suffix, state


def rooted_code(state):
    following, _ = _layout(tuple(map(len, state.words)))
    return _traversal(tuple(chain.from_iterable(state.words)), following, state.opposite, 0, None)


def blind(root, ceiling, choose):
    choices = menu(ceiling, 60)
    todo = [root]
    leaves = Counter()
    nodes = 0
    while todo:
        state = todo.pop()
        nodes += 1
        if nodes > 20000:
            raise AssertionError('Bounded control exceeded its node budget.')
        if not rim_ok(state) or not frames_ok(state):
            continue
        if closed(state):
            leaves[rooted_code(state)] += 1
        else:
            _, moves = choose(state, choices, ceiling)
            todo.extend(child for _, child in moves)
    return leaves, nodes


class GrowthOrderTests(unittest.TestCase):
    def test_known_dart_marked_maps(self):
        from parquet_sixty_q27_growth_order import choose
        known = recorded_cores()
        for code in known:
            for marking in oriented_markings(code):
                with self.subTest(darts=len(code), root=marking[-1]):
                    replay(marking, choose, facet_count(code))
                    replay(marking, choose, MAX_FACES)

    def test_canonical_rim_on_seven_patterns(self):
        from parquet_sixty_q27_growth_order import choose
        from parquet_sixty_q27_rim_symmetry import canonical_rim_ok

        # Six independent triangle markings from Q9 and the frozen Q27 archive,
        # plus a decagon-bridge marking. The specified darts are in the
        # orientation of the original canonical stored map.
        roots = {
            '0002ff8000c522368bb62d528ff9f7301c49c3ae65cb70bc312f89715046fd1a': {16: 2, 23: 1, 82: 2},
            '17c3cbf8cb2c8ecc16a0af7c2328237f6f7f5f0dc1f234057315d1055c61811a': {87: 6},
            '6edd2cefd92003072ff56824063f09e986d62251c360ac5890a4f04aca1c2810': {82: 2},
            '5610a9468f2097227049caea5988a43f90d3ba516ed74b3a2dcbde9ea08c297c': {26: 2},
            '8293e7a2087de6ce3750ed941ded64a58a2ef4003f70a747e8b5e193dafeb4cf': {68: 2},
        }
        base = Path(__file__).resolve().parents[1] / 'output/parquet-sixty-single-quad'
        with gzip.open(base / 'b9-final/reduced-core-lower-bound.json.gz') as f:
            codes = {key:v['core_code'] for key,v in json.load(f)['core_witnesses'].items() if key in roots}
        with gzip.open(base / 'q27-bulk/core-replay-fixtures.json.gz') as f:
            for row in json.load(f):
                key = sha256(repr(tuple(map(tuple, row['code']))).encode()).hexdigest()
                if key in roots:
                    codes[key] = row['code']
        self.assertEqual(codes.keys(), roots.keys())
        symmetric = partial(choose, canonical_rim=True)
        for key, darts in roots.items():
            code = codes[key]
            flags = list(oriented_markings(code))
            for dart, stabilizer_order in darts.items():
                offset, = [i for i in range(0, len(flags), 6) if flags[i][-1] == dart]
                accepted = 0
                for marking in flags[offset:offset+6]:
                    _, terminal = replay(marking, choose, MAX_FACES)
                    if canonical_rim_ok(terminal):
                        replay(marking, symmetric, MAX_FACES)
                        accepted += 1
                with self.subTest(core=key, root=dart):
                    self.assertEqual(accepted, stabilizer_order)

    def test_blind_endings(self):
        from parquet_sixty_q27_growth_order import choose
        for i, code in enumerate(recorded_cores()):
            ceiling = facet_count(code)
            marking = next(oriented_markings(code))
            reference, _ = replay(marking, old_choice, ceiling)
            # Leaving one extra facet available supplies other genuine completions.
            for depth in ((8, 10) if i == 0 else (8,)):
                root = reference[-depth]
                with self.subTest(darts=len(code), depth=depth):
                    old, _ = blind(root, ceiling + 1, old_choice)
                    new, _ = blind(root, ceiling + 1, choose)
                    self.assertIn(_traversal(*marking, None), old)
                    self.assertEqual(new, old)
                    self.assertTrue(all(count == 1 for count in new.values()))


def facet_count(code):
    following = tuple(row[1] for row in code)
    return sum(min(_face_cycle(following, d)) == d for d in range(len(code)))


if __name__ == '__main__':
    unittest.main()
