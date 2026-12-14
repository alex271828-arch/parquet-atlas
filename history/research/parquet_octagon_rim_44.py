"""A common exposed-edge obstruction for anchored octagon belts 34 and 44.

The edge face E3 on seed vertices 3,4 is a trapezoid. Its opposite edge joins
a corner triangle at the left end and a pentagon at the right end. The only
possible interior-dihedral cosines on this rim edge are disjoint between ends.
All signs and exclusions are certified by outward-rounded Arb arithmetic.
"""
from itertools import product

from flint import arb, ctx
from parquet_layer_belts import layer_cycle_balls
from parquet_layer_links import angle
from parquet_octagon_anchored import FACE
from parquet_trivalent_ring import trig_ball


def rim_fold_menu(near, other, spoke):
    """Enclose the rim fold beside `near` for two fixed incident sectors.

    Both uses have remaining angular budget <= pi and a nonintegral gap
    label. The gap is the angle between the outer rays u,v of the two known
    sectors. With two missing sectors there is one new ray w. The diagonal
    uv separates the known spoke from w in the strictly convex vertex link.
    """
    c, s = trig_ball(near)
    d, t = trig_ball(other)
    gap_cos = c*d + s*t*spoke
    assert -1 < gap_cos < 1
    gap_sin = (1-gap_cos*gap_cos).sqrt()
    single_label = 2*arb.pi()/(arb.pi()-gap_cos.acos())
    assert not single_label.contains_integer()
    budget = 2-angle(near)-angle(other)
    assert 0 < budget <= 1

    # At most two missing sectors. If two, each is strictly smaller than
    # 120 degrees because the other uses at least 60 degrees.
    first_cos = (d-c*gap_cos)/(s*gap_sin)
    assert -1 < first_cos < 1
    menu = {}
    for a, b in product((3, 4, 5), repeat=2):
        if angle(a)+angle(b) >= budget:
            continue
        ca, sa = trig_ball(a)
        cb, _ = trig_ball(b)
        second_cos = (cb-ca*gap_cos)/(sa*gap_sin)
        if second_cos < -1 or second_cos > 1:
            continue
        assert -1 < second_cos < 1
        # The two spherical triangle angles at u sum to the rim dihedral.
        menu[a,b] = (first_cos*second_cos
                     - ((1-first_cos*first_cos)*(1-second_cos*second_cos)).sqrt())
    return menu


def certify(row):
    """Check the common E3 obstruction across every assignment of a census row."""
    assert row['belt_index'] in (34, 44)
    for layer in row['survivors']:
        edges, corners = layer['edge_words'], layer['corner_words']
        assert tuple(edges[3]) == (3, 3, 6, 6) and tuple(edges[4]) == (5,)*5
        assert tuple(corners[3]) == (3, 3, 3) and not corners[4]
    with ctx.workprec(192):
        spokes = layer_cycle_balls(FACE, row['corner_states'])[2]
        left = rim_fold_menu(6, 3, spokes[3][1])
        right = rim_fold_menu(6, 5, spokes[4][0])
        assert set(left) == {(3, 5), (5, 3)} and set(right) == {(3, 3)}
        assert all(not x.overlaps(y) for x in left.values() for y in right.values())
        return {
            'seed_edge_index': 3,
            'assignments_excluded': len(row['survivors']),
            'left_fold_cosines': {str(k): str(v) for k, v in left.items()},
            'right_fold_cosines': {str(k): str(v) for k, v in right.items()},
        }


if __name__ == '__main__':
    import json
    from pathlib import Path

    data = Path(__file__).resolve().parents[1] / 'output' / 'parquet-octagon-anchored-layers.json'
    rows = json.loads(data.read_text())['belts']
    print(json.dumps({row['belt_index']: certify(row) for row in rows
                      if row['belt_index'] in (34, 44)}, indent=2))
