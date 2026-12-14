"""Unmarked closed parquet types containing Q=(6,6,12,12)^2 after retirement.

Aggregate the angle-labelled maps of the right prism, the one- and two-wall
capped prisms and the triangle/trapezoid slabs. Check all maps for retired
face words and identify them under arbitrary re-rootings and reflection.

In the all-T hexagon the two growing trapezoids of the bottom layer sit
on opposite edges. Write b and c for their positive bottom widths and
normalize the common lower spoke to one. The six odd-direction seed
edges all have length one, so the seed closes exactly when b=c. Thus
each alternating set of three hexagon edges has lengths 1,1,1+b.

An upper continuation is a trivalent cap on this horizontal hexagon.
The upper-link proof permits alternating (3,4) or (3,5). Each of the
alternating subsets includes a growing lower trapezoid. The upper 3-fold
of the (3,5) choice is obtuse on it, as is the lower fold. This excludes
(3,5). For (3,4), the three 4-panels are rectangles; the three 3-panels
are triangles or 60-based trapezoids and lose the common upper spoke
length s. The half-turn interchanges phases. Either 0<s<1, with a
hexagonal top, or s=1, where two shrinking sides vanish together. The
standard second-rim angle budget forces a single face in both cases.
"""
import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

from flint import ctx
from parquet_eleven_333_layer import canonical_face
from parquet_eleven_333_witnesses import interleave
from parquet_f_cap_witnesses import add, canonical_map, left, scale, trig_tables, verify_geometry
from parquet_hp_outer import ball
from parquet_mixed_chains import REAL, trig
from parquet_octagon_all_quad import FACE
from parquet_octagon_rim_rectangles import model as prism_model
from parquet_octagon_tz_layers import CERTIFICATES, census as layer_census
from parquet_trivalent_survey import FACES

OUTPUT = Path(__file__).resolve().parents[1] / 'output'


def model(pattern, phase=None, collapsed=False):
    # Flip the verified slab across a horizontal plane so its seed is at z=0.
    b = CERTIFICATES[pattern][0]
    a = (0, 1, 0, 0, 1, 0)
    outer_lengths = interleave(tuple(x+1 for x in a), b)
    seed_lengths = interleave(a, tuple(x+1 for x in b))
    zero, one, root3 = REAL(0), REAL(1), REAL(3).sqrt()
    half = one/2
    h = (root3-1).sqrt()
    vertices = []
    faces = []

    def vertex(p):
        if p not in vertices:
            vertices.append(p)
        return vertices.index(p)

    def cap(ids, lengths, total):
        active = [i for i, length in enumerate(lengths) if length != 0]
        labels = tuple(total//((i-active[j-1]) % total) for j, i in enumerate(active))
        return [ids[i] for i in active], labels

    d = (one, zero)
    p, q = (zero, zero), (half, root3/2-1)
    outer, seed, dirs = [], [], []
    for i in range(12):
        dirs.append(d)
        outer.append(vertex((*p,h)))
        seed.append(vertex((*q,zero)))
        p = add(p, scale(d,outer_lengths[i]))
        q = add(q, scale(d,seed_lengths[i]))
        d = add(scale(d,root3/2),scale(left(d),half))
    faces.append(cap(seed, seed_lengths, 12))
    for i in range(12):
        j = (i+1)%12
        ids = list(dict.fromkeys((seed[i],seed[j],outer[j],outer[i])))
        labels = (3,3,3) if len(ids)==3 else (6,6,3,3) if i%2==0 else (3,3,6,6)
        faces.append((ids,labels))
    if phase is None:
        faces.append(cap(outer, outer_lengths, 12))
        return vertices, faces
    assert pattern == "TTTTTT" and phase in (0,1)
    middle = outer[::2]
    shrinking = set(range(phase,6,2))
    length = one if collapsed else half
    top = []
    for j, idx in enumerate(middle):
        rect = (j-1)%6 if j in shrinking else j
        xy = add(vertices[idx][:2],scale(left(dirs[2*rect]),length/root3))
        top.append(vertex((*xy,h+length*(REAL(2)/3).sqrt())))
    upper_lengths = [outer_lengths[2*j] - (length if j in shrinking else zero) for j in range(6)]
    assert sum(x==0 for x in upper_lengths) == (2 if collapsed else 0)
    for j in range(6):
        k = (j+1)%6
        assert vertices[top[k]][:2] == add(vertices[top[j]][:2],scale(dirs[2*j],upper_lengths[j]))
        ring = list(dict.fromkeys((middle[j],middle[k],top[k],top[j])))
        labels = (4,)*4 if j not in shrinking else ((3,)*3 if len(ring)==3 else (3,3,6,6))
        faces.append((ring,labels))
    faces.append(cap(top,upper_lengths,6))
    return vertices, faces


def slab_maps():
    with ctx.workprec(192):
        first = layer_census()
        assert set(first['closed_witnesses']) == set(CERTIFICATES)
        trig_table = {120//n:(-trig(n,True)[0],trig(n,True)[1]) for n in (3,4,6,12)}
        found = {}
        for pattern in CERTIFICATES:
            choices = [(None,False)]
            if pattern=='TTTTTT':
                choices.extend((parity,collapse) for parity in (0,1) for collapse in (False,True))
            for phase, collapsed in choices:
                vertices, faces = model(pattern, phase, collapsed)
                approx = [tuple(ball(c) for c in v) for v in vertices]
                verify_geometry((vertices,faces),(approx,faces),trig_table)
                code = canonical_map(faces)
                assert sum(len(cycle) for cycle,_ in faces)//2 == len(vertices)+len(faces)-2
                if phase==1:
                    assert found[code][:2] == (pattern, 'two_tips' if collapsed else 'three_trapezoids')
                    continue
                assert code not in found
                terminal = canonical_face(faces[-1][1])
                if phase is not None:
                    assert terminal == ((3,3,6,6) if collapsed else (6,)*6)
                found[code] = (pattern, 'immediate' if phase is None else ('two_tips' if collapsed else 'three_trapezoids'), faces)
        assert len(found)==9
        return found


def census():
    retired = {canonical_face(word) for word in FACES if 30 in word}
    eleven = canonical_face((6,) + (12,)*10)
    retired.add(eleven)
    seed = canonical_face(FACE)
    seen, rows = set(), []

    def add_type(family, descriptor, faces):
        words = {canonical_face(w) for _, w in faces}
        assert seed in words and words.isdisjoint(retired)
        code = canonical_map(faces)
        assert code not in seen
        seen.add(code)
        rows.append({'family': family, **descriptor,
                     'unmarked_map_sha256': sha256(repr(code).encode()).hexdigest(),
                     'faces': [{'vertices': ring, 'angle_labels': word} for ring, word in faces]})

    with ctx.workprec(192):
        exact_trig, ball_trig = trig_tables()
        exact = prism_model((2, 2), {}, exact_trig)
        verify_geometry(exact, prism_model((2, 2), {}, ball_trig), exact_trig)
        add_type('right_prism', {}, exact[1])

        capped = json.loads((OUTPUT/'parquet-octagon-rectangle-closures.json').read_text())
        for row in capped['closures']:
            faces = [(f['vertices'], tuple(f['angle_labels'])) for f in row['faces']]
            family = {2: 'one_capped_wall', 41: 'two_opposite_capped_walls'}[row['belt']]
            add_type(family, {'belt': row['belt'], 'cap_types': row['cap_types']}, faces)
            assert rows[-1]['unmarked_map_sha256'] == row['unmarked_map_sha256']

        excluded = []
        for _, (pattern, cap, faces) in slab_maps().items():
            if any(canonical_face(word) in retired for _, word in faces):
                assert canonical_face(faces[-1][1]) == eleven
                excluded.append(pattern)
                continue
            family = 'slab' if cap == 'immediate' else 'slab_with_extra_band'
            add_type(family, {'belt': 5, 'pattern': pattern,
                              'terminal_word': canonical_face(faces[-1][1])}, faces)
        assert excluded == ['TZZZZZ']

    # The (5,5) certificate also excludes both belts having just one 5.
    five = json.loads((OUTPUT/'parquet-octagon-all-quad-55.json').read_text())
    eliminated = {tuple(b) for b in five['all_quadrivalent_belts_with_the_same_excluded_window']}
    assert five['surviving_first_layers_up_to_symmetry'] == 0
    for key in ('33', '34', '44'):
        belt = json.loads((OUTPUT/f'parquet-octagon-all-quad-{key}.json').read_text())
        assert belt['rim_survivors_up_to_symmetry'] == 0
        eliminated.add(tuple(belt['belt']))
    assert eliminated == {(3,3), (3,4), (3,5), (4,4), (4,5), (5,5)}
    return {'seed': FACE, 'excluded_face_words': sorted(retired),
            'distinct_unmarked_closed_types': len(seen),
            'counts_by_family': dict(Counter(r['family'] for r in rows)),
            'excluded_slab_with_eleven_gon': excluded[0],
            'all_quadrivalent_belts_eliminated': sorted(eliminated), 'types': rows}


if __name__ == '__main__':
    print(json.dumps(census(), indent=2))
