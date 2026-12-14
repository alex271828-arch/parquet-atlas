"""Verify the reversible pentagonal cut between the NACab and NABCDE core families."""
from collections import Counter
import json

from parquet_pass_b_empty_decagons import face_word
from parquet_pass_b_genetics import OUT, darts, read_gz
from parquet_pass_b_vertex_parents import candidates, clip, remove_caps
from parquet_sixty_q27_core_geometry import CoreTopology


def wheel_tip(t):
    """Find the fivefold tip pointing to five distinct pentagons of the contact cycle."""
    rim = {face for ends in t.optional.values() for _, face in ends}
    assert len(rim) == len(t.optional) == 5
    stars = {star[0]: star for star in t.stars}
    choices = []
    for vertex, star in stars.items():
        if tuple(t.label[d] for d in star) != (3,) * 5:
            continue
        ends = [t.vid[t.twin[d]] for d in star]
        faces_hit = set()
        for d, end in zip(star, ends):
            opposite = stars[end]
            if sorted(t.label[s] for s in opposite) != [5, 6, 6]:
                break
            if t.label[t.twin[d]] != 6 or t.label[t.follow[d]] != 6:
                break
            faces_hit.update(t.fid[s] for s in opposite if t.label[s] == 5)
        else:
            if faces_hit == rim and len(set(ends)) == 5:
                choices.append((vertex, star, ends))
    (vertex, star, ends), = choices
    assert all(face_word(t, t.faces[t.fid[d]]) == (3, 6, 3, 6) for d in star)
    assert len({t.fid[d] for d in star}) == 5
    outer_tips = {t.vid[t.follow[t.follow[d]]] for d in star}
    assert outer_tips == set(t.optional) and outer_tips.isdisjoint(ends)
    return dict(tips=[vertex], contacts=[sorted((vertex, end)) for end in ends])


def hub(t):
    degree = Counter(face for ends in t.optional.values() for _, face in ends)
    assert sorted(degree.values()) == [3, 3, 3, 3, 3, 5]
    face, = (f for f, n in degree.items() if n == 5)
    assert face in candidates(t, {5})
    assert all(face_word(t, t.faces[t.fid[t.twin[d]]]) == (3,) * 3 for d in t.faces[face])
    return face


def verify():
    groups = json.loads((OUT / 'contact-atlas.json').read_bytes())['classes']
    cycle, = (g for g in groups if g['component_names'] == ['pentagon'])
    wheel, = (g for g in groups if g['component_names'] == ['pentagonal wheel'])
    assert (cycle['pentagons'], cycle['sites'], wheel['pentagons'], wheel['sites']) == (5, 5, 6, 10)
    codes = read_gz(OUT / 'residual-core-codes.json.gz')
    wheels = {darts(codes[k]) for k in wheel['cores']}
    cycles = {darts(codes[k]) for k in cycle['cores']}
    assert len(cycles) == len(wheels) == 143

    # Discover the two directions independently and compare the entire labelled maps.
    to_wheel = {c: clip(c, wheel_tip(CoreTopology(c))) for c in cycles}
    assert set(to_wheel.values()) == wheels
    for w in wheels:
        t = CoreTopology(w)
        c, inverse = remove_caps(t, [hub(t)])
        assert c in cycles and to_wheel[c] == w and clip(c, inverse) == w

    weights = json.loads((OUT / 'ordinary-core-union.json').read_bytes())['fibers']
    totals = tuple(sum(weights[k]['types'] for k in g['cores']) for g in (cycle, wheel))
    assert totals == (cycle['pass_types'], wheel['pass_types']) == (2718, 61361)
    print(f'{len(to_wheel)} inverse pairs of canonical angle-labelled core maps')
    print(f'Pass-B types: NACab {totals[0]:,}, NABCDE {totals[1]:,}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable verification assertions')
    verify()
