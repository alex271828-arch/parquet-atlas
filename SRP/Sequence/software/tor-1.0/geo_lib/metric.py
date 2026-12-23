"""Reuse identical squared coordinate differences during exact chord checks."""
from geo_lib.algebraic import A, bind, ptr, ulong

_hash = bind('qqbar_hash', [ptr], ulong)


class Distances:
    """Cache by exact scalar equality, up to signs and axis permutations.

    Hashes accelerate lookup only. Every matching bucket is checked by qqbar.
    """
    def __init__(self):
        self.values = {}
        self.count = 0
        self.parts = {}
        self.lengths = {}

    def index(self, x):
        sign = x.sign()
        if not sign:
            return 0
        x = -x if sign < 0 else x
        bucket = self.values.setdefault(_hash(x.p), [])
        for v, index in bucket:
            if v == x:
                return sign * index
        self.count += 1
        bucket.append((x, self.count))
        return sign * self.count

    def for_points(self, xyz):
        """Return an exact squared-distance function on the given labels."""
        keys = [tuple(self.index(v) for v in p) for p in xyz]

        def distance(i, j):
            terms = []
            for axis, (a, b) in enumerate(zip(keys[i], keys[j])):
                if a == b:
                    continue
                # Swapping the endpoints or negating both leaves the
                # squared difference invariant.
                small, large = sorted((abs(a),abs(b)))
                term = (small, large if a*b >= 0 else -large)
                if term not in self.parts:
                    dx = xyz[i][axis] - xyz[j][axis]
                    self.parts[term] = dx*dx
                terms.append(term)
            key = tuple(sorted(terms))
            if key not in self.lengths:
                self.lengths[key] = sum((self.parts[t] for t in key), A(0))
            return self.lengths[key]

        return distance
