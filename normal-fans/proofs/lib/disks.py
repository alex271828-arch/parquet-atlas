"""Complete a disk from a rigid spherical collar using a node dictionary.
Each boundary item is an exposed dart and the consecutive sector labels
already present at its source. The polar metric uses exact cosine indices.
"""
from collections import Counter, defaultdict
from functools import cache
from math import lcm
from runpy import run_path
from pathlib import Path
from flint import arb
from .spherical import states, trig, tri_cos, ball, quad_constraints, trig_ball, middle

base = Path(__file__).resolve().parent
canon = run_path(str(base/'core/maps.py'))['canon']
metric = run_path(str(base/'core/metric.py'))
pool, Reject, C, S = [metric[k] for k in ('pool','Reject','C','S')]
turn = lcm(*range(3,61))

@cache
def area(w):
    return 2*turn + sum(2*turn//j-turn for j in w)

def polygon(w,*args):
    for k in w:
        if k not in C:
            C[k],S[k] = map(metric["R"],trig(k,True))
    return metric["polygon"](w,*args)

@cache
def readings(i,j):
    return [(i,)+s for s in states(i,60) if s[0]==j]

def setup(book):
    global full, cont
    full = set(book)
    cont = defaultdict(set)
    for w in book:
        for r in range(1,len(w)):
            cont[w[:r]].add((w[r],r+1==len(w)))
    options.cache_clear()

@cache
def real(z):
    return ball(pool[z])


@cache
def determine(w, z, y=-1):
    try:
        if len(w) == 3:
            c = polygon(w)
        elif len(w) == 4:
            c = polygon(w, z)
        else:
            assert len(w) == 5 and y != -1
            c = polygon(w, z, y)
        if c[0] != z or (y != -1 and c[-1] != y):
            return False
        return c
    except Reject:
        return False


@cache
def possible(w, z):
    if len(w) == 3:
        return real(z).overlaps(-tri_cos(*w, False))
    if len(w) == 4:
        return not any(
            a - b * real(z) < 0 for a, b in quad_constraints(w[0], w[1:], trig_ball)
        )
    return True


@cache
def options(a, b, z, prev, nxt, prevseq, nxtseq):
    # b and a are the old label strings at the target and source
    # of the exposed edge. A closing sector gives a second length.
    ls = []
    for i, ic in cont[b[::-1]]:
        for j, jc in cont[a]:
            for w in readings(i, j):
                if (
                    ic
                    and (w[-1],) + nxtseq not in full
                    and not cont.get((w[-1],) + nxtseq)
                ):
                    continue
                if (
                    jc
                    and prevseq + (w[2],) not in full
                    and not cont.get(prevseq + (w[2],))
                ):
                    continue
                if ic and middle(i, w[1:], -real(z), -real(nxt)) is None:
                    continue
                if jc and middle(j, w[2:] + w[:1], -real(prev), -real(z)) is None:
                    continue
                if not possible(w, z):
                    continue
                if len(w) == 5 and not ic and not jc:
                    return None
                ls.append((w, ic, jc))
    return ls


def shapes(menu, z, prev, nxt):
    for w, ic, jc in menu:
        if len(w) == 5 and not ic:
            c = determine(w[1::-1] + w[:1:-1], z, prev)
            if c:
                c = c[:1] + c[:0:-1]
        else:
            c = determine(w, z, nxt if ic else -1)
        if c and (not jc or c[1] == prev) and (not ic or c[-1] == nxt):
            yield w, c


class Search:
    def __init__(self):
        self.label = []
        self.step = []
        self.twin = []
        self.cos = []
        self.stats = Counter()
        self.closed = set()

    def face(self, w, c):
        n = len(self.label)
        self.label.extend(w)
        self.cos.extend(c)
        self.step.extend(range(n + 1, n + len(w)))
        self.step.append(n)
        self.twin.extend([-1] * len(w))
        return n

    def pair(self, i, j):
        assert self.twin[i] == self.twin[j] == -1 and self.cos[i] == self.cos[j]
        self.twin[i] = j
        self.twin[j] = i
        self.trail.append((i, j))

    def root(self, w, c, cut):
        self.trail = []
        assert w in full and len(w) == len(c)
        # Start at a triangle, then use one known wall at each quadrilateral.
        k = next(i for i,s in enumerate(c) if len(s)==2)
        shape = [None]*len(w)
        for j in range(len(w)):
            i = (j+k) % len(w)
            u = (w[i],)+c[i]
            assert len(u) in (3,4)
            shape[i] = polygon(u) if len(u)==3 else polygon(u,shape[i-1][-1])
        B = []
        for i, (f, s, z) in enumerate(zip(w, c, shape)):
            d = self.face((f,) + s, z)
            # Node u_i sits at the beginning of the outer segment of chamber i.
            B.append((d + 1, (c[i - 1][-1], s[0])))
            for j in range(1, len(s) - 1):
                B.append((d + 1 + j, (s[j],)))
            if i:
                self.pair(d - 1, d)
        self.pair(len(self.label) - 1, 0)
        assert all(a not in full and cont.get(a) for _, a in B)
        if cut(w,c,shape):
            self.stats["cut"] += 1
            return
        self.grow([B], 4 * turn - sum(area((f,) + s) for f, s in zip(w, c)))

    def clean(self, B):
        """Zip adjacent exposed sides whenever a node word is full."""
        while True:
            if len(B) < 2:
                return None
            saturated = -1
            for i, (d, a) in enumerate(B):
                if a in full:
                    saturated = i
                elif not cont.get(a):
                    return None
            if saturated < 0:
                return B if len(B) >= 3 else None
            i = saturated
            B = B[i:] + B[:i]
            d, a = B[-1]
            e, _ = B[0]
            if self.cos[d] != self.cos[e]:
                return None
            self.pair(d, e)
            if len(B) == 2:
                return [] if a in full else None
            j, b = B[1]
            B = [(j, a + b)] + B[2:-1]

    def grow(self, holes, left):
        """Either cross the chosen wall into a new chamber or pair two exposed darts."""
        self.stats["visits"] += 1
        if holes and not left:
            return
        if not holes:
            assert left == 0
            self.stats["closed"] += 1
            rows = tuple(
                (k, self.step[self.twin[i]], self.twin[i])
                for i, k in enumerate(self.label)
            )
            self.closed.add(canon(rows))
            return
        other = holes[:-1]
        B = holes[-1]
        m = len(B)
        idx = None
        best = (10**6, 0)
        for i in range(m):
            d, a = B[i]
            e, b = B[(i + 1) % m]
            z, prev, nxt = self.cos[d], self.cos[B[i - 1][0]], self.cos[e]
            # A first unbounded label would force the cosine above .99.
            if not 100 * real(z) < 99:
                continue
            cand = options(a, b, z, prev, nxt, B[i - 1][1], B[(i + 2) % m][1])
            if cand is None:
                continue
            njoin = sum(self.cos[B[(i + j) % m][0]] == z for j in range(3, m - 2))
            rating = (len(cand) + njoin, -float(real(z)))
            if rating < best:
                best = rating
                idx = i
                chosen = (cand, z, prev, nxt)
                if best[0] == 0:
                    return
        if idx is None:
            if self.impossible(B):
                self.stats["interval"] += 1
                return
            raise ArithmeticError(
                ("free boundary", [(a, real(self.cos[i])) for i, a in B])
            )
        B = B[idx:] + B[:idx]
        d, a = B[0]
        e, b = B[1]
        cand = shapes(*chosen)
        n = len(self.label)
        q = len(self.trail)

        def undo():
            while len(self.trail) > q:
                i, j = self.trail.pop()
                self.twin[i] = self.twin[j] = -1
            for u in (self.label, self.twin, self.step, self.cos):
                del u[n:]

        for w, cs in cand:
            if area(w) > left:
                continue
            x = self.face(w, cs)
            self.pair(d, x)
            H = (
                [(x + 1, a + w[1:2])]
                + [(x + j, (w[j],)) for j in range(2, len(w))]
                + [(e, w[:1] + b)]
                + B[2:]
            )
            h = self.clean(H)
            if h is not None:
                self.grow(other + ([h] if h else []), left - area(w))
            undo()
        for j in range(3, m - 2):
            f, t = B[j]
            if self.cos[d] != self.cos[f]:
                continue
            self.pair(d, f)
            l = self.clean([(e, t + b)] + B[2:j])
            u, v = B[j + 1]
            r = self.clean([(u, a + v)] + B[j + 2 :])
            if l is not None and r is not None:
                self.grow(other + [h for h in (l, r) if h], left)
            undo()

    def impossible(self, B):
        """Bisect the common cosine of the two missing sectors at a node.

        Test their other sides too whenever the next boundary node would
        then have just one missing sector. The argument uses only the fan
        at the node, regardless of which chambers are already in the disk.
        """
        m = len(B)
        for k, (_, a) in enumerate(B):
            gaps = [t[len(a) :] for t in sorted(full) if t[: len(a)] == a]
            if not gaps or any(len(v) != 2 for v in gaps):
                continue

            def side(f, x, sign):
                def edge(i):
                    return -real(self.cos[B[i % m][0]])

                def node(i):
                    return B[i % m][1]

                if sign < 0:
                    b, c = node(k - 1), node(k - 2)
                    y, v = edge(k - 1), edge(k - 2)
                else:
                    b, c = node(k + 1)[::-1], node(k + 2)[::-1]
                    y, v = edge(k), edge(k + 1)
                if not (100 * y > -99 and 100 * v > -99):
                    return True
                for j, done in cont[b]:
                    for w in readings(f, j):
                        o = middle(f, w[1:], y, x)
                        if o is None:
                            continue
                        if done:
                            if v.overlaps(o[0]):
                                return True
                            continue
                        for h, last in cont[b + (j,)]:
                            if not last:
                                return True
                            for l, _ in cont[c]:
                                if any(
                                    middle(h, t[1:], v, o[0]) is not None
                                    for t in readings(h, l)
                                ):
                                    return True
                return False

            def live(x, d):
                self.stats["subboxes"] += 1
                if not any(side(g, x, -1) and side(f, x, 1) for f, g in gaps):
                    return False
                if d >= 22:
                    return True
                return live(x.lower().union(x.mid()), d + 1) or live(
                    x.mid().union(x.upper()), d + 1
                )

            if not live(arb(0, 1), 0):
                return True
        return False
