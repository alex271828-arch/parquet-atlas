"""Cheap coordinate contraction from original fixed-distance requirements.

This retains every solution of the supplied chord equations. It is only the
coordinate consequence |x_v-x_w| <= prescribed chord length; it introduces no
normal, variable denominator, branch choice, or positive acceptance test.
"""
from flint import arb
from monotone_ball import anchored_intersection


class InconsistentBalls(Exception):
    pass


class RadiusBoxes:
    def __init__(self, requirements):
        self.adjacency = {}
        for (a, b), squared_lengths in requirements.items():
            # Every listed length is required. The narrowest valid upper
            # bound therefore suffices for this necessary coordinate test.
            upper = min((length.sqrt().abs_upper() for length in squared_lengths),
                        key=lambda value: float(value))
            radius = arb(0, upper)
            self.adjacency.setdefault(a, []).append((b, radius))
            self.adjacency.setdefault(b, []).append((a, radius))

    @staticmethod
    def intersection(old, restriction):
        try:
            candidate = anchored_intersection(old, restriction)
        except ValueError as exc:
            raise InconsistentBalls from exc
        if candidate.contains(old):
            return old, False
        return candidate, True

    def contract(self, points, changed, passes=3):
        out = dict(points)
        frontier = set(changed)
        updates = 0
        for _ in range(passes):
            following = set()
            visited = set()
            for a in sorted(frontier):
                if a not in out:
                    continue
                for b, radius in self.adjacency.get(a, ()):
                    edge = tuple(sorted((a, b)))
                    if b not in out or edge in visited:
                        continue
                    visited.add(edge)
                    for target, anchor in ((a, b), (b, a)):
                        coordinate = list(out[target])
                        tightened = False
                        for axis in range(3):
                            coordinate[axis], reduced = self.intersection(
                                coordinate[axis], out[anchor][axis] + radius)
                            tightened |= reduced
                        if tightened:
                            out[target] = tuple(coordinate)
                            following.add(target)
                            updates += 1
            if not following:
                break
            frontier = following
        return out, updates
