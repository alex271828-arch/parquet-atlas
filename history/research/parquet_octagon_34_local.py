"""Certify common fold values at the outer vertices of the (3,4) octagon belt.

The two rectangles at the 6 corners form the same patch used to isolate
the (4,4) roots. The other half of the belt has triangle corner faces.
"""
from functools import cache

from flint import ctx

from parquet_hp_window import quad_domain
from parquet_layer_links import interval_outer_link
from parquet_mixed_chains import REAL
from parquet_octagon_44_roots import rational, root_ball
from parquet_octagon_55_windows import spoke_cosines
from parquet_octagon_remaining_screen import PANELS, sites


SITES = sites(3, 4)
TRIANGLE, TRAPEZOID = PANELS


def check_layout(panels, corners):
    """Check the hypotheses of the common (4,4) root and rim certificates."""
    assert tuple(corners) == tuple((m,) * m for _, m in SITES)
    assert len(panels) == 8 and all(w in PANELS for w in panels)
    assert panels[3:6] == (TRIANGLE, TRAPEZOID, TRIANGLE)
    # Edges 3 and 5 each have a mixed (4,3,3) tip. Edge 4 has (4,6)
    # tips. Each neighbouring 12--12 edge, 2 or 6, has (3,3,3) or (3,6)
    # tips. These are precisely the alternatives in the (4,4) exclusion
    # of the complement of the three isolating intervals.


@cache
def _panel_choices(root):
    """Permitted panels at the isolated root, in cyclic order around the seed."""
    with ctx.workprec(192):
        x = root_ball(root.bracket)
        low, high = quad_domain(6, (3, 3, 3))
        assert REAL.lt(low, REAL(rational(root.bracket[0])))
        assert REAL.lt(REAL(rational(root.bracket[1])), high)
        # Reversing each symmetric seed link exchanges mixed and like
        # edges. Applying the two equal adjacent transfers returns x.
        folds = {site: spoke_cosines(*site, x) for site in set(SITES)}
        choices = []
        for i, (left, right) in enumerate(zip(SITES, SITES[1:] + SITES[:1])):
            if i in (3, 5):
                # Existence of this single-sector completion is an exact
                # root equality, certified by certified_roots().
                choices.append((TRIANGLE,))
                continue
            mixed = int(left[0] != right[0])
            a, b = left[1], right[1]
            u, v = folds[left][mixed], folds[right][mixed]
            triangle = interval_outer_link((a, 3, b), (u, v))
            ends = interval_outer_link((a, 6), (u,)), interval_outer_link((6, b), (v,))
            assert triangle is not None and None not in ends
            choices.append(tuple(p for p, ok in zip(PANELS, (triangle, all(ends))) if ok))
        return tuple(choices)


def local_root_labels(assignment, roots):
    """Return exactly the common outer-link roots of a screened assignment.

    roots is the result of parquet_octagon_44_roots.certified_roots().
    """
    panels, corners = assignment
    check_layout(panels, corners)
    return tuple(n for n, root in sorted(roots.items())
                 if all(p in allowed for p, allowed in zip(panels, _panel_choices(root))))
