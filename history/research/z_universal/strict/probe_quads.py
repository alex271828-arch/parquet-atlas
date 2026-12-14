"""Propagate one interval through a connected network of quadrivalent stars."""

import json
import sys
from collections import defaultdict
from pathlib import Path

from probe import g  # loads the shared collar and link modules
from eight_collars_propagate import add, div, hinge, meet, mul, sub, trig
from metric import geometry


def reject(fs, limit=512):
    h, _ = geometry._backend()
    stars = h.rings(g.output_map(fs)["faces"])
    ends = defaultdict(list)
    bounds = {}
    for edges, angles in stars.values():
        for j, e in enumerate(edges):
            w = tuple(angles[j:] + angles[:j])
            bounds[e] = meet(bounds.get(e, hinge.FREE), hinge.bound(w))
            if len(edges) == 4:
                ends[e].append((w, edges[j:] + edges[:j]))

    # The first traversal reaches a spanning tree. Every other encounter
    # must overlap the already recorded interval, even on a cycle.
    def fails(edge, iv):
        d = dict(bounds)
        d[edge] = iv
        stack = [edge]
        seen = set()
        while stack:
            x = stack.pop()
            if x in seen:
                continue
            seen.add(x)
            for w, es in ends[x]:
                a, b, c, f = map(trig, w)
                z = add(mul(a[0], f[0]), mul(mul(a[1], f[1]), d[x]))
                opp = div(sub(z, mul(b[0], c[0])), mul(b[1], c[1]))
                for e, t in zip(
                    es[1:], (hinge.advance(w, d[x]), opp, hinge.advance(w[::-1], d[x]))
                ):
                    d[e] = meet(d[e], t)
                    if d[e][0] > d[e][1]:
                        return True
                    if e not in seen:
                        stack.append(e)
        return False

    count = 0

    def part(edge, iv):
        nonlocal count
        count += 1
        lo, hi = iv
        if lo > hi or fails(edge, iv):
            return True
        if count >= limit or hi - lo <= 1:
            return False
        mid = (lo + hi) // 2
        return part(edge, (lo, mid)) and part(edge, (mid, hi))

    # Use the narrowest initial domain in each connected component.
    done = set()
    for edge in sorted(list(ends), key=lambda e: bounds[e][1] - bounds[e][0]):
        if edge in done:
            continue
        stack = [edge]
        while stack:
            x = stack.pop()
            if x in done:
                continue
            done.add(x)
            for _, es in ends[x]:
                stack.extend(es)
        count = 0
        if part(edge, bounds[edge]):
            return True, (edge, count)
    return False, None


if __name__ == "__main__":
    for file in sys.argv[1:]:
        for i, f in enumerate(
            json.loads(Path(file).read_text())["positive_length_maps"]
        ):
            print(i, reject(f), flush=True)
