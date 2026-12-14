"""Exact first-layer length constraints on the (5,5) belt about (6,12^10).

The input widths b_i are seed edges, t_i are the spoke lengths at v_i.
Panel i connects v_i to v_(i+1), with indices modulo eleven. Lower face
closure, rectangle leg equality and positivity of every pentagon side
are checked in model(). Supporting planes are checked in the witness.
"""
import json

from flint import ctx

from parquet_eleven_333_witnesses import verify as check_base_dissections
from parquet_eleven_belts import FACE
from parquet_f_cap_witnesses import add, left, scale, verify_geometry
from parquet_hp_outer import ball
from parquet_mixed_chains import REAL, tri_cos, trig


def pentagon_upper_lengths(base, left_leg, right_leg):
    """Lengths from the left and right outer spoke ends to the shared apex.

    Resolving the two apex coordinates along and perpendicular to the base
    fixes both unknowns. The slopes use azimuths 36 and 72 degrees.
    """
    inverse_phi = (REAL(5).sqrt() - 1) / 2
    return (right_leg + inverse_phi * (base - left_leg),
            left_leg + inverse_phi * (base - right_leg))


def model(widths, spokes):
    widths = tuple(REAL(x) for x in widths)
    spokes = tuple(REAL(x) for x in spokes)
    n = len(FACE)
    assert len(widths) == len(spokes) == n
    assert all(REAL.gt(x, 0) for x in (*widths, *spokes))
    zero, one = REAL(0), REAL(1)
    d = (one, zero)
    v = (zero, zero, zero)
    directions, vertices = [], []
    c12, s12 = trig(12, True)
    for width in widths:
        u = (*d, zero)
        directions.append(u)
        vertices.append(v)
        v = add(v, scale(u, width))
        d = add(scale(d, -c12), scale(left(d), s12))
    assert v == vertices[0]

    # Coordinate frame of a side facet: u runs along the seed edge, p rises
    # perpendicular to u in its own plane. Interior angles determine its fold.
    c5, s5 = trig(5, True)
    c10, s10 = trig(10, True)
    basal_folds = {5: tri_cos(12, 5, 4, True), 4: tri_cos(12, 4, 5, True)}
    tips = [None]*n
    apices, cycles = [], [(list(range(n)), FACE)]
    upper_edges = []
    for i, u in enumerate(directions):
        j = (i+1) % n
        label = 5 if i % 2 == 0 else 4
        fold = basal_folds[label]
        p = (-fold*u[1], fold*u[0], (one-fold*fold).sqrt())
        if label == 4:
            assert spokes[i] == spokes[j]
            a = add(vertices[i], scale(p, spokes[i]))
            b = add(vertices[j], scale(p, spokes[j]))
            ids = [i, j, n+j, n+i]
        else:
            left_top, right_top = pentagon_upper_lengths(widths[i], spokes[i], spokes[j])
            assert REAL.gt(left_top, 0) and REAL.gt(right_top, 0)
            a = add(vertices[i], scale(add(scale(u, c5), scale(p, s5)), spokes[i]))
            b = add(vertices[j], scale(add(scale(u, -c5), scale(p, s5)), spokes[j]))
            apex = add(a, scale(add(scale(u, -c10), scale(p, s10)), left_top))
            assert apex == add(b, scale(add(scale(u, c10), scale(p, s10)), right_top))
            ids = [i, j, n+j, 2*n+len(apices), n+i]
            apices.append(apex)
            upper_edges.extend((left_top, right_top))
        for k, tip in ((i, a), (j, b)):
            assert tips[k] is None or tip == tips[k]
            tips[k] = tip
        cycles.append((ids, (label,)*label))
    return (vertices + tips + apices, cycles), upper_edges


def certify():
    ctx.prec = 192
    witness, = [w for w in check_base_dissections() if w['panels'] == 'TTTTTT']
    widths = witness['lower_direction_lengths'][:-1]
    spokes = (1,)*len(FACE)
    patch, lengths = model(widths, spokes)
    assert all(x == 1 for x in lengths)
    vertices, faces = patch
    balls = [tuple(ball(x) for x in p) for p in vertices]
    trig_table = {120//n: (-trig(n, True)[0], trig(n, True)[1]) for n in (4, 5, 6, 12)}
    verify_geometry(patch, (balls, faces), trig_table)
    return {'basal_widths': widths, 'spoke_lengths': spokes,
            'pentagon_upper_lengths_in_left_right_pairs': [1]*len(lengths),
            'parquet_base_dissection': witness['lower_tiles'],
            'verified_supported_seed_and_first_layer_facets': len(faces)}


if __name__ == '__main__':
    print(json.dumps(certify(), indent=2))
