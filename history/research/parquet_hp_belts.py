"""Certify the local corner-angle belts of Hp=(6,6,30,5,5,5,30).

Run with python3.10 research/parquet_hp_belts.py to print the JSON census
with outer obstructions and the verified witnesses associated to each belt.
The local tests require strict convex spherical links, agreement of the
dihedral along every seed edge, and an admissible angle pair on its other face.
"""

import json
from collections import Counter
from fractions import Fraction
from itertools import product

from flint import arb, ctx
from flint.types._gr import gr_real_arb_ctx

from parquet_hexagon_belts import check_five_link
from parquet_hp_fives import (
    ENTER, PENTA, certify_asymmetric, certify_nonright, trig_bounds,
)
from parquet_hp_window import (
    A, B, Q, U, REAL, TILTED, certify as arm_pairs, free_quad_centers,
    quad_domain, sine,
)
from parquet_mixed_chains import Undecided, edge_admits, four_states, quad_step, tri_cos, trig
from parquet_trivalent_ring import ANGLE, DEN, stars, trig_ball


FACE = (6, 6, 30, 5, 5, 5, 30)
ARM_NAMES = {A: "A", B: "B", Q: "Q", U: "U"}
BALLS = gr_real_arb_ctx.new(192)


def ball(x):
    return arb(repr(BALLS(x)))


def exact_out(state, x):
    """Unique outgoing cosine at a strict trivalent or quadrivalent 5-link."""
    if len(state) == 2:
        if tri_cos(5, *state, True) == x:
            return tri_cos(5, *state[::-1], True)
        return None
    result = quad_step(5, state, (x, sine(x)), True)
    return result[0] if result is not None else None


def outer_steps(thirty_state, x):
    """The outermost 5, oriented from 30 toward the middle of the 5-run."""
    rows = []
    incoming = ball(x)
    for state in stars(5) + four_states(5):
        if not edge_admits(thirty_state[0], state[0]):
            continue
        if len(state) == 2:
            out = exact_out(state, x)
            if out is not None:
                rows.append((state, ball(out)))
        else:
            try:
                result = quad_step(5, state, (incoming, sine(incoming)), False)
                if result is not None:
                    rows.append((state, result[0]))
            except Undecided:
                out = exact_out(state, x)
                if out is not None:
                    rows.append((state, ball(out)))
    return rows


def center_gap(left, right, x, y):
    """Cosine across the missing sector of a four-link with both folds set."""
    cf, sf = trig_ball(5)
    cl, sl = trig_ball(left)
    cr, sr = trig_ball(right)
    return (cl*cf*cr + sf*(cl*sr*y + sl*cr*x)
            + sl*sr*(sine(x)*sine(y) - cf*x*y))


def pinned_centers(left, right, x, y):
    """All 5-runs with valence <=4 and prescribed exterior input cosines."""
    result = []
    arms = product(outer_steps(left, x), outer_steps(right, y))
    for (a, xa), (b, xb) in arms:
        for middle in stars(5) + four_states(5):
            pattern = (a, middle, b)
            if left == right and x == y and pattern > (b, middle[::-1], a):
                continue
            if not (edge_admits(a[-1], middle[0]) and edge_admits(middle[-1], b[-1])):
                continue
            if len(middle) == 2:
                if not (xa.overlaps(tri_cos(5, *middle, False))
                        and xb.overlaps(tri_cos(5, *middle[::-1], False))):
                    continue
            elif not center_gap(middle[0], middle[-1], xa, xb).overlaps(trig_ball(middle[1])[0]):
                continue
            # Ball overlap is only a screen; every surviving link and equality
            # is checked in the real algebraic numbers, with strict convexity.
            x_inner = exact_out(a, x)
            y_inner = exact_out(b, y)
            assert x_inner is not None and y_inner is not None
            out = exact_out(middle, x_inner)
            if out is not None and out == y_inner:
                result.append(pattern)
    return result


def ring(left, right, chain):
    a, middle, b = chain
    return (right[1], left[1][::-1], left[0][::-1], a, middle, b[::-1], right[0])


def reflect(corners):
    return tuple(corners[(1 - i) % len(FACE)][::-1] for i in range(len(FACE)))


def validate_ring(corners):
    for i, state in enumerate(corners):
        angles = [ANGLE[n] for n in (FACE[i], *state)]
        assert 2*max(angles) < sum(angles) < 2*DEN
        assert edge_admits(state[-1], corners[(i+1) % len(FACE)][0])


def certify():
    ctx.prec = 192
    pairs = arm_pairs()
    lo, hi = quad_domain(30, Q)
    # The free fold is the same on edges 2 and 5 by the identical arm
    # transfers back from their common 6--6 edge. Endpoints are degenerate.
    cos60, sin60 = trig(60, True)
    bound = -sin60 / (cos60 * REAL(3).sqrt())  # tan(pi/30)/sqrt(3)
    assert lo == -bound and hi == bound
    assert trig_bounds(ENTER[0], ENTER[0])[0] > ball(hi)
    assert ball(lo) > trig_bounds(ENTER[1], ENTER[1])[0]

    nonupright_fives = certify_nonright()
    mixed_fives = certify_asymmetric()
    free_fours = free_quad_centers()

    # U forces an adjacent label 4, excluding PENTA at that outside 5.
    # At the middle 5 a pentavalent link requires 3 on both incoming
    # edge faces. Thus both outside 5s must have the tilted state.
    assert not edge_admits(4, 3)
    upright_steps = outer_steps(U, REAL(0))
    assert {s for s, _ in upright_steps} == {U, (4, 3, 3)}
    assert exact_out(U, REAL(0)) == REAL(0)
    assert exact_out((4, 3, 3), REAL(0)) == TILTED
    check_five_link(TILTED)
    upright_fives = [((4, 3, 3), PENTA, (4, 3, 3))]

    rows = []
    orbits = set()
    indexed = set()
    by_arms = Counter()
    for left, right, x, y in pairs:
        names = ARM_NAMES[left[0]] + "-" + ARM_NAMES[right[0]]
        if x is None:
            assert left == right and left[0] == Q and y is None
            fours = free_fours
            fives = nonupright_fives
        else:
            fours = pinned_centers(left[0], right[0], x, y)
            if left[0] == right[0] == U:
                fives = upright_fives
            elif left[0] == U and right[0] == Q:
                assert x == REAL(0)
                upper = Fraction('92.1')
                assert trig_bounds(92, 92)[0] > ball(y) > trig_bounds(upper, upper)[0]
                fives = mixed_fives
            else:
                assert left[0] == right[0] and x == y
                assert not REAL.lt(x, lo) and not REAL.gt(x, hi)
                fives = nonupright_fives
        for chain in fours + fives:
            corners = ring(left, right, chain)
            mirror = reflect(corners)
            validate_ring(corners)
            validate_ring(mirror)
            assert reflect(mirror) == corners
            orbit = frozenset((corners, mirror))
            assert orbit not in orbits
            orbits.add(orbit)
            indexed.update(orbit)
            rows.append({
                "arm_pair": names,
                "corner_states": corners,
                "degrees": [len(s) + 1 for s in corners],
                "reflection_fixed": corners == mirror,
                "fixed_index_multiplicity": len(orbit),
                "dihedral_parameters": int(x is None and chain in fives),
            })
            by_arms[names] += 1

    fixed = sum(row["reflection_fixed"] for row in rows)
    assert len(rows) == len(orbits) == (len(indexed) + fixed)//2
    assert sum(row["fixed_index_multiplicity"] for row in rows) == len(indexed)
    assert by_arms == {"A-A": 3, "B-B": 3, "U-U": 6, "U-Q": 1, "Q-Q": 6}
    assert (len(rows), len(indexed), fixed) == (19, 22, 16)
    assert sum(row["dihedral_parameters"] for row in rows) == 3
    return {
        "face": FACE,
        "convention": (
            "Vertex i has label face[i]. Its state lists the other sectors from "
            "incoming edge i-1 to outgoing edge i. Reflection sends i to 1-i "
            "modulo 7 and reverses each state."
        ),
        "arms": {
            "orientation": (
                "Both 30-states are read from 5 toward 6. In each representative "
                "the first arm passes through vertices 2 and 1, the second through 6 and 0."
            ),
            "thirty_states": {name: state for state, name in ARM_NAMES.items()},
        },
        "local_belts_up_to_reflection": len(rows),
        "local_belts_with_fixed_indices": len(indexed),
        "reflection_fixed_belts": fixed,
        "belts_up_to_reflection_by_arm_pair": dict(by_arms),
        "one_parameter_belts_up_to_reflection": sum(row["dihedral_parameters"] for row in rows),
        "continuous_fold": {
            "edges": [2, 5],
            "parameter": "Common interior dihedral cosine",
            "open_interval": "(-tan(pi/30)/sqrt(3), tan(pi/30)/sqrt(3))",
        },
        "belts": rows,
    }


def stars_from_facets(facets):
    """Walk the oriented fan of other faces at each vertex of facet zero."""
    uses = {}
    for i, facet in enumerate(facets):
        vertices = facet["vertices"]
        for a, b in zip(vertices, vertices[1:] + vertices[:1]):
            uses.setdefault(tuple(sorted((a, b))), []).append(i)
    rim = facets[0]["vertices"]
    corners = []
    for i, vertex in enumerate(rim):
        previous = rim[i-1]
        face = 0
        state = []
        while True:
            pair = uses[tuple(sorted((previous, vertex)))]
            assert len(pair) == 2 and face in pair
            face = pair[1] if pair[0] == face else pair[0]
            if face == 0:
                assert previous == rim[(i+1) % len(rim)]
                break
            facet = facets[face]
            vertices = facet["vertices"]
            j = vertices.index(vertex)
            state.append(facet["corner_labels"][j])
            a, b = vertices[j-1], vertices[(j+1) % len(vertices)]
            previous = b if previous == a else a
        corners.append(tuple(state))
    return tuple(corners)


def classification():
    from parquet_hexagon_outer import certify as double_tilt
    from parquet_hp_b_outer import certify as b_obstruction
    from parquet_hp_five_side import WINDOWS, certify as five_side
    from parquet_hp_q_six import BOXES, certify as resonances
    from parquet_hp_witnesses import verify

    census = certify()
    assert WINDOWS == tuple((Fraction(a, 10000), Fraction(b, 10000)) for a, b, _ in BOXES)
    census["outer_checks"] = {
        "A_and_Q_30_5_edges": five_side(),
        "Q_resonance_box_counts": resonances(),
        "B_adjacent_edge_faces": b_obstruction(),
        "adjacent_tilts_at_middle_5": double_tilt(),
    }
    rows = census["belts"]
    by_stars = {}
    for row in rows:
        corners = row["corner_states"]
        by_stars[corners] = by_stars[reflect(corners)] = row
        row["realized_cap_pairs"] = []
    witnesses = verify()["witnesses"]
    for example in witnesses:
        row = by_stars[stars_from_facets(example["facets"])]
        row["realized_cap_pairs"].append(example["cap_kinds"])
    for row in rows:
        row["closed_type_count"] = len(row["realized_cap_pairs"])
        if row["arm_pair"] == "U-U":
            double = row["degrees"][4] == 5
            assert bool(row["closed_type_count"]) != double
            row["closure_test"] = "incompatible rays at the outer tip" if double else "prism and cap construction"
        else:
            assert row["closed_type_count"] == 0
            row["closure_test"] = "incompatible outer links on the 30 arm"
    counts = sorted(row["closed_type_count"] for row in rows if row["closed_type_count"])
    assert counts == [1, 4, 4, 16]
    census["realizable_belt_classes"] = len(counts)
    census["one_layer_types_occurring_in_closed_polyhedra"] = sum(counts)
    census["closed_unmarked_types"] = sum(counts)
    census["cap_pair_order"] = ["6-6 side", "one 5-5 side (up to reflection)"]
    return census


if __name__ == "__main__":
    print(json.dumps(classification(), indent=2))
