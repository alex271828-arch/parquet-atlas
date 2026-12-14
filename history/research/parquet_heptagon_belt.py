"""Certify the belt at the heptagonal face (5,30,3,30,30,3,30)."""

from flint import arb, ctx, fmpq

from parquet_all_four import certify as check_window
from parquet_five_window import certify as check_five_at_pentagon_angle
from parquet_mixed_chains import REAL, edge_admits, four_states, quad_step, tri_cos
from parquet_trivalent_ring import stars, trig_ball


def extensions(face, previous, incoming):
    """Extend one oriented half-belt, matching the shared fold in QQbar."""
    for state in stars(face) + four_states(face):
        if not edge_admits(previous[-1], state[0]):
            continue
        if len(state) == 3:
            outgoing = quad_step(face, state, incoming, True)
            if outgoing is not None:
                yield state, outgoing
        elif tri_cos(face, *state, True) == incoming[0]:
            cosine = tri_cos(face, *state[::-1], True)
            yield state, (cosine, (1 - cosine*cosine).sqrt())


def certify():
    ctx.prec = 192
    upright = (4, 4)
    assert check_five_at_pentagon_angle()["belts_with_a_degree_five_corner"] == 0
    assert check_window()["surviving_windows"] == [(upright, upright, upright)]

    # The 3 next to an upright 30 has an incident sector labelled 4 or 12.
    # In degree five only (3; 4,3,3,3) fits, with defect pi/6. Its normal
    # triangle has included angle 120 and sides 90 and >40 degrees. The
    # lower bound for the last side comes from the next 30 (checked above).
    z = (arb.pi()/9).tan()
    angle = fmpq(2, 3)
    area = 2*(arb.sin_pi_fmpq(angle)*z/(1 + arb.cos_pi_fmpq(angle)*z)).atan()
    assert area > arb.pi()/6

    # With the anchored sector (4 or 12), every other sector at the 3
    # is strictly below 150 degrees by defect or the triangle inequality.
    # The 30 stars have labels at most 7. The shared 60 cutoff is ample.
    first = list(extensions(3, upright, (REAL(0), REAL(1))))
    half = [(s, t) for s, fold in first for t, _ in extensions(30, s, fold)]
    assert [s for s, _ in first] == [upright, (4,3,3), (4,3,4), (4,3,5), (12,3,3)]
    assert half == [(upright, upright)]
    # Reflection supplies the other half. At the opposite 30--30 edge
    # the two upright stars match. The right prism witnesses the belt.

    # In a mixed upright wall pair the required missing sector at the
    # upper end of the vertical has cosine cos(base angle)/2.
    for label in (3, 5, 30):
        gap = trig_ball(label)[0]/2
        assert all(not gap.overlaps(trig_ball(n)[0]) for n in (3, 4, 5))
    return [s for s, _ in first], half


if __name__ == "__main__":
    first, half = certify()
    print("States at the first 3:", first)
    print("States extending through the next 30:", half)
