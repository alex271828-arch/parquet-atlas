"""Construct a single walk, starting with a rigid unit regular face.

Distances here and in the interval kernel are squared. Only cofacial
distances are prescribed. Integer masks describe sets of placed labels.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
import math
from time import monotonic

from geo_lib.algebraic import A, arb_of, chord, cosine, sine


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


@lru_cache(None)
def polygon(n):
    x = y = A(0)
    result = []
    for i in range(n):
        result.append((x, y, A(0)))
        x, y = x + cosine(2*i, n), y + sine(2*i, n)
    return result


@lru_cache(None)
def affine(n, a, b, c, v):
    # Ratios of oriented areas. Each area is proportional to the
    # product of the three signed half-angle sines on the circumcircle.
    def weight(j, k):
        return (sine(v-a,n)*sine(k-v,n))/(sine(j-a,n)*sine(k-j,n))
    return weight(b,c), weight(c,b)


def interval(a):
    if a == 0 or a == 1:
        return (float(a),)*2
    b = arb_of(a, 144)
    return (math.nextafter(float(b.lower()), -math.inf),
            math.nextafter(float(b.upper()), math.inf))


class Map:
    def __init__(self, faces):
        self.faces = faces
        self.n = len({v for f in faces for v in f})
        self.all = (1 << self.n)-1
        self.stars = defaultdict(list)
        self.masks = []
        self.radii = [A(0), A(1)]
        self._circle = {}
        self.d = [[0]*self.n for _ in range(self.n)]
        self.adj = [0]*self.n
        for fi, f in enumerate(faces):
            self.masks.append(sum(1 << v for v in f))
            for j, v in enumerate(f):
                self.stars[v].append(fi)
                for i, w in enumerate(f[:j]):
                    r = chord(len(f), min(j-i, len(f)+i-j))
                    if r not in self.radii:
                        self.radii.append(r)
                    code = self.radii.index(r)
                    if self.d[v][w] not in (0, code):
                        raise ValueError('conflicting face chords')
                    self.d[v][w] = self.d[w][v] = code
                    self.adj[v] |= 1 << w
                    self.adj[w] |= 1 << v

    def close(self, s):
        while True:
            old = s
            for v in bits(self.all ^ s):
                if (self.adj[v] & s).bit_count() >= 3:
                    s |= 1 << v
            if s == old:
                return s

    def openings(self, deadline):
        # Saturating all finite placements cannot make another seed necessary.
        frontier = [(self.close(m), i, ()) for i, m in enumerate(self.masks)]
        for k in range(3):
            if monotonic() >= deadline:
                raise TimeoutError('planning')
            solutions = [(fi, seeds) for s, fi, seeds in frontier if s == self.all]
            if solutions:
                return k, solutions
            if k == 2:
                break
            new = []
            seen = set()
            for s, fi, seeds in frontier:
                if monotonic() >= deadline:
                    raise TimeoutError('planning')
                for v in bits(self.all ^ s):
                    pair = self.adj[v] & s
                    if pair.bit_count() != 2:
                        continue
                    a, b = bits(pair)
                    # Reference frame for this circle must be rigid already.
                    if not self.d[a][b]:
                        continue
                    for c in bits(s & self.adj[a] & self.adj[b]):
                        if self.circle(v, a, b, c):
                            break
                    else:
                        continue
                    t = self.close(s | (1 << v))
                    key = (t, fi, seeds + (v,)) if t == self.all else (t, fi)
                    if key not in seen:
                        seen.add(key)
                        new.append((t, fi, seeds+(v,)))
            frontier = new
        return None, []

    def circle(self, v, a, b, c):
        code = tuple(self.d[x][y] for x,y in ((a,b),(a,c),(b,c),(a,v),(b,v)))
        return self.circle_coeff(code)

    def circle_coeff(self, code):
        cache = self._circle
        if code not in cache:
            uu, vv, bc, r, s = (self.radii[i] for i in code)
            uv = (uu+vv-bc)/2
            g = uu*vv-uv*uv
            x = (r+uu-s)/(2*uu)
            h = r-x*x*uu
            cache[code] = (x, (h*uu/g).sqrt(), -uv/uu, (h/g).sqrt()) if min(h.sign(),g.sign())>0 else None
        return cache[code]

    def step(self, v, s, level):
        known = self.adj[v] & s
        if known.bit_count() < 3:
            return None
        # Place a regular face affinely as soon as three of its points are fixed.
        for fi in self.stars[v]:
            mask = self.masks[fi] & s
            if mask.bit_count() >= 3:
                f = self.faces[fi]
                a,b,c = sorted(bits(mask), key=lambda w:level[w])[:3]
                params = (len(f), *(f.index(w) for w in (a,b,c,v)))
                return (0, max(level[a],level[b],level[c])+1, -known.bit_count(), v), (2,v,a,b,c,params)
        d = self.d
        choices = []
        for tri in combinations(bits(known), 3):
            a,b,c = sorted(tri, key=lambda w: -sum(d[w][x]==1 for x in tri))
            params = (d[v][a],d[v][b],d[v][c],d[a][b],d[a][c],d[b][c])
            # If a previous vertex solves the same three radii, only its
            # reflection can be new. In particular avoid division by the
            # small separation of opposite tips of a near-folded fan.
            other = -1
            for w in bits(self.adj[a] & self.adj[b] & self.adj[c] & s):
                if all(d[w][x]==d[v][x] for x in tri):
                    other = w
                    break
            tied = sum(bool(t) for t in params[3:])
            special = other >= 0 and params[:5] == (1,1,1,1,1)
            cost = 1 if special else 2 if tied == 3 else 3 if other >= 0 else 4
            depth = max(level[x] for x in tri) + cost
            score = (cost,depth,-tied, sum(level[x] for x in tri),a,b,c)
            choices.append((score,(3,v,a,b,c,(*params,other))))
        score, op = min(choices)
        return (1 if score[0]==1 else 2, score[1], -known.bit_count(), v), op

    def build(self, fi, seeds):
        f = self.faces[fi]
        fixed = dict(zip(f, polygon(len(f))))
        ops = [(9,v,0,0,0,xyz[:2]) for v,xyz in fixed.items()]
        s = self.masks[fi]
        level = {v:0 for v in f}
        angles = iter(seeds)
        slot = 0
        while s != self.all:
            options = [step for v in bits(self.all ^ s) if (step:=self.step(v,s,level))]
            if options:
                score,op = min(options, key=lambda x:x[0])
                v = op[1]
                level[v] = score[1]
            else:
                v = next(angles)
                a,b = bits(self.adj[v] & s)
                c = min((w for w in bits(s & self.adj[a] & self.adj[b])
                         if self.circle(v,a,b,w)), key=level.get)
                op = (12 if not slot else 8,v,a,b,c,self.circle(v,a,b,c))
                level[v] = max(level[a], level[b], level[c])+1
                slot += 1
            s |= 1<<v
            ops.append(op)
        assert slot == len(seeds)
        return Plan(self, fi, seeds, fixed, ops, level)


class Plan:
    def __init__(self, model, fi, seeds, fixed, ops, level):
        self.model, self.fi, self.fixed = model, fi, fixed
        self.seeds, self.ops, self.k = seeds, ops, len(seeds)
        self.score = (sum(op[0]==3 and op[-1][-1]<0 for op in ops),
                      max(level.values()), sum(level.values()), -len(fixed), fi, seeds)

    def description(self):
        return {'base':self.fi, 'seeds':list(self.seeds),
                'steps':[[t,v,a,b,c,*([p[-1]] if t==3 else [])] for t,v,a,b,c,p in self.ops]}

    def program(self):
        model = self.model
        rows = []
        def emit(*items):
            rows.append(' '.join(map(str,items)))
        emit(model.n, self.k, len(model.radii)-1)
        for value in model.radii[1:]:
            emit(*interval(value))
        placed = set()
        for t,v,a,b,c,p in self.ops:
            if t==2:
                p = affine(*p)
            args = p if t==3 else [z for x in p for z in interval(x)]
            # Cross-check every cofacial chord to a previously placed vertex.
            checks = [(w,r) for w,r in enumerate(model.d[v]) if r and w in placed]
            emit(t,v,a,b,c,*args,len(checks),*(x for pair in checks for x in pair))
            placed.add(v)
        emit(len(model.faces))
        for f in model.faces:
            emit(len(f), *f)
        return '\n'.join(rows)+'\n'
