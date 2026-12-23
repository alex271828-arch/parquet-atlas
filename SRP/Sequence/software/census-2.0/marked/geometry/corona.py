"""Complete propagation of a rigid corner around one marked polygon."""
from collections import defaultdict
import time
from flint import arb, ctx


class Corona:
    def __init__(self, links, n, bits, merge=True):
        ctx.prec = bits
        self.merge = merge
        self.n = n
        self.c = (2 * arb.pi() / n).cos()
        self.s = (2 * arb.pi() / n).sin()
        sizes = set(k for w in links for k in w)
        self.cos = {k: (arb.pi() * (1 - arb(2)/k)).cos() for k in sizes}
        self.sin = {k: (arb.pi() * (1 - arb(2)/k)).sin() for k in sizes}
        self.cos[4], self.sin[4] = arb(0), arb(1)
        words = set()
        for link in links:
            for orient in (link, link[::-1]):
                for i, size in enumerate(orient):
                    if size == n:
                        words.add(orient[i:] + orient[:i])
        self.options = defaultdict(list)
        for w in sorted(words):
            assert len(w) in (3, 4), (n, w)
            self.options[w[1]].append(w)

    def initial(self, p, q):
        cp, sp, cq = self.cos[p], self.sin[p], self.cos[q]
        x = -(cq + cp*self.c)/(sp*self.s)
        z2 = 1-x*x
        if not z2 > 0:
            raise ArithmeticError('Initial rigid corner not certified nondegenerate')
        return x, z2.sqrt()

    def step(self, p, x, z, w, stats):
        q = w[-1]
        cp, sp, cq, sq = self.cos[p], self.sin[p], self.cos[q], self.sin[q]
        c, s = self.c, self.s
        stats['transitions_tested'] += 1
        if len(w) == 3:
            residual = -sp*x*s-cp*c-cq
            if not residual.contains(0):
                stats['rigid_mismatches'] += 1
                return []
            return [((sp*x*c-cp*s)/sq, sp*z/sq)]
        r = w[2]
        a, b = sq*(sp*x*c-cp*s), sq*sp*z
        d = self.cos[r] + cq*(sp*x*s+cp*c)
        norm = a*a+b*b
        if not norm > 0:
            raise ArithmeticError('Circle-line normal may vanish')
        disc = norm-d*d
        if disc < 0:
            stats['negative_discriminants'] += 1
            return []
        if not disc > 0:
            stats['tangent_enclosures'] += 1
        f = disc.nonnegative_part().sqrt()/norm
        return [(d*a/norm-b*f, d*b/norm+a*f),
                (d*a/norm+b*f, d*b/norm-a*f)]

    def add(self, states, p, x, z):
        # Floating-point conversions only choose a bucket. Every member is
        # retained inside the coordinatewise rigorous union of that bucket.
        key = ((p, round(float(x.mid()), 11), round(float(z.mid()), 11))
               if self.merge else (p, len(states), 0))
        if key in states:
            oldx, oldz = states[key]
            states[key] = oldx.union(x), oldz.union(z)
        else:
            states[key] = x, z

    def run(self, p, q, max_states=500000):
        start = time.monotonic()
        stats = dict(transitions_tested=0, rigid_mismatches=0,
                     negative_discriminants=0, tangent_enclosures=0,
                     closure_mismatches=0, possible_closures=0)
        result = dict(seed=[self.n, p, q], bits=ctx.prec, stats=stats)
        try:
            x0, z0 = self.initial(p, q)
            first = self.step(p, x0, z0, (self.n, p, q), stats)
            assert len(first) == 1
            states = {}
            self.add(states, q, *first[0])
            result['layer_counts'] = [1]
            for i in range(1, self.n):
                following = {}
                for (pnow, _, _), (x, z) in states.items():
                    for w in self.options[pnow]:
                        if i == self.n-1 and w[-1] != p:
                            continue
                        for xx, zz in self.step(pnow, x, z, w, stats):
                            if i == self.n-1:
                                if xx.overlaps(x0) and zz.overlaps(z0):
                                    stats['possible_closures'] += 1
                                else:
                                    stats['closure_mismatches'] += 1
                            else:
                                self.add(following, w[-1], xx, zz)
                states = following
                result['layer_counts'].append(len(states))
                if len(states) > max_states:
                    raise ArithmeticError('State resource bound reached')
            result['status'] = ('EXCLUDED' if stats['possible_closures'] == 0
                                else 'NOT_EXCLUDED')
        except ArithmeticError as exc:
            result['status'] = 'UNRESOLVED'
            result['reason'] = str(exc)
        result['elapsed_seconds'] = round(time.monotonic()-start, 3)
        return result
