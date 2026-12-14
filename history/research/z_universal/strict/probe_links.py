"""Narrow edge cosines in every cyclic chart of each vertex link."""

from functools import cache

from probe import g  # loads the shared collar and link modules
from eight_tri_links import Chart
from metric import geometry
from mixed_links import boxes_for_mask, mask_for_boxes


@cache
def cover(word, n):
    return Chart(word, n, n)


def reject(fs, n=128):
    """True requires an empty domain. A fixed point is inconclusive."""
    h, _ = geometry._backend()
    faces = g.output_map(fs)["faces"]
    stars, domains = [], {}
    for edges, angles in h.rings(faces).values():
        word = "".join({60: "3", 108: "5", 120: "6"}[a] for a in angles)
        for j, e in enumerate(edges):
            domains[e] = (1 << n) - 1
            stars.append((edges[j:] + edges[:j], cover(word[j:] + word[:j], n)))
    stars.sort(key=lambda t: len(t[0]))
    changed = True
    while changed:
        changed = False
        for edges, chart in stars:
            valid = (1 << chart.count) - 1
            for i, e in enumerate(edges):
                valid &= boxes_for_mask(chart.cover[i], domains[e])
                if not valid:
                    return True
            for i, e in enumerate(edges):
                new = mask_for_boxes(valid, chart.cover[i], domains[e])
                if new != domains[e]:
                    domains[e] = new
                    changed = True
    return False
