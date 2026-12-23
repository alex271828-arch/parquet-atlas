"""Construct regular-panel/three-sphere plans solely from the supplied face cycles."""
import math
from collections import defaultdict, deque
from functools import lru_cache
from itertools import combinations

from flint import arb, ctx


def endpoints(x):
    """Decimal round-trip of these floats still encloses the Arb result."""
    if abs(x) < arb(1e-25):
        return -1e-24, 1e-24
    lo = math.nextafter(float(x.lower()), -math.inf)
    hi = math.nextafter(float(x.upper()), math.inf)
    if not (math.isfinite(lo) and math.isfinite(hi) and arb(lo) <= x and x <= arb(hi)):
        raise ArithmeticError('uncertain polygon interval conversion')
    return lo, hi


@lru_cache(maxsize=None)
@ctx.workprec(120)
def polygon(n):
    xy = [(arb(0), arb(0))]
    for i in range(n - 1):
        angle = arb.pi() * (2*i) / n
        x, y = xy[-1]
        xy.append((x + angle.cos(), y + angle.sin()))
    return xy


@lru_cache(maxsize=None)
@ctx.workprec(120)
def coefficients(n, a, b, c, x):
    """Affine coordinates of x in three prescribed vertices of a regular polygon."""
    points = polygon(n)
    def diff(i):
        return tuple(k-l for k, l in zip(points[i], points[a]))
    def cross(u, v):
        return u[0]*v[1] - u[1]*v[0]
    u, v, w = diff(b), diff(c), diff(x)
    det = cross(u, v)
    return *endpoints(cross(w, v)/det), *endpoints(cross(u, w)/det)


# One index per distinct prescription. A shared unit edge has code 1.
CHORD_CODES = {(n, k): i for i, (n, k) in enumerate(
    ((n, k) for n in range(3, 12) for k in range(2, n//2+1)), 2)}


def chord(n, gap):
    return 1 if gap == 1 else CHORD_CODES[n, gap]


@lru_cache(None)
@ctx.workprec(120)
def chord_table():
    table = [(1., 1.)]
    for n, gap in CHORD_CODES:
        x, y = polygon(n)[gap]
        table.append(endpoints(x*x + y*y))
    return str(len(table)) + "\n" + "".join(f"{lo} {hi}\n" for lo,hi in table)


def oriented(face, a, b):
    i = face.index(a)
    step = 1 if face[(i+1) % len(face)] == b else -1
    if face[(i+step) % len(face)] != b:
        raise ValueError('Hinge seed vertices must form a boundary edge')
    return [face[(i+step*j) % len(face)] for j in range(len(face))]


def rooted_faces(patch, root, start, end):
    """Traverse edge neighbors in cyclic order from a marked directed face edge."""
    queue = deque([(root, start, end)])
    visited = {root}
    numbering, face_ids, cycles = {}, [], []
    while queue:
        fi, u, v = queue.popleft()
        ring = oriented(patch.faces[fi],u,v)
        face_ids.append(fi)
        cycles.append(tuple(numbering.setdefault(w, len(numbering)) for w in ring))
        for a,b in zip(ring,ring[1:]+ring[:1]):
            for neighbor in patch.edges[tuple(sorted((a,b)))]:
                if neighbor not in visited:
                    visited.add(neighbor)
                    queue.append((neighbor,b,a))
    return tuple(cycles),list(numbering),face_ids


class FacePatch:
    def __init__(self, faces, original_indices):
        self.faces = [faces[i] for i in original_indices]
        self.indices = original_indices
        self.face_sets = [set(f) for f in self.faces]
        self.distances = defaultdict(dict)
        self.stars = defaultdict(list)
        self.edges = defaultdict(list)
        self.suppliers = defaultdict(list)
        for fi, face in enumerate(self.faces):
            for i, a in enumerate(face):
                self.stars[a].append(fi)
                self.edges[tuple(sorted((a, face[i-1])))].append(fi)
                for j, b in enumerate(face[:i]):
                    gap = min(i-j, len(face)-i+j)
                    r = chord(len(face), gap)
                    self.distances[a][b] = self.distances[b][a] = r
                    self.suppliers[min(a,b), max(a,b)].append(fi)

    def score_seed(self, a, b):
        group = self.face_sets[a] | self.face_sets[b]
        inside = sum(len(group & self.distances[v].keys()) for v in group)//2
        fixed = sum(len(self.faces[i])*(len(self.faces[i])-1)//2 for i in (a,b))-1
        outside = [len(group & d.keys()) for v,d in self.distances.items() if v not in group]
        return inside-fixed, max(outside, default=0), sum(n >= 3 for n in outside), len(group)

    def build(self, a, b):
        u, v = sorted(self.face_sets[a] & self.face_sets[b])
        known = self.face_sets[a] | self.face_sets[b]
        fixed = oriented(self.faces[a], u, v)
        hinged = oriented(self.faces[b], u, v)
        steps = []
        constraints = {a, b}
        def attach(row, checks, attachment=None):
            if attachment is not None:
                constraints.add(attachment)
            pairs = [(row[1], w) for w, _ in checks]
            if row[0] == 3:
                x, y, z = row[2:5]
                pairs += [(row[1], x), (row[1], y), (row[1], z)]
                pairs += [(j,k) for (j,k), code in zip(((x,y),(x,z),(y,z)), row[-3:]) if code]
            for j, k in pairs:
                sources = self.suppliers[min(j,k), max(j,k)]
                if not any(i in constraints for i in sources):
                    constraints.add(sources[0])
            steps.append((row, checks))

        for kind, face in enumerate((fixed, hinged)):
            for j, k in enumerate(face):
                if kind and j < 2:
                    continue
                x, y = polygon(len(face))[j]
                checks = [(t, r) for t,r in self.distances[k].items() if kind and t in fixed[2:]]
                attach([kind, k, *endpoints(x), *endpoints(y)], checks)
        score = 0
        splits = 0
        while True:
            options = []
            for k, dist in self.distances.items():
                anchored = known & dist.keys()
                if k in known or len(anchored) < 3:
                    continue
                fi = next((i for i in self.stars[k] if len(known & self.face_sets[i]) >= 3), None)
                if fi is not None:
                    face = self.faces[fi]
                    ids = [i for i, w in enumerate(face) if w in known]
                    i,j,l = max(combinations(ids,3), key=lambda t:
                                (t[1]-t[0])*(t[2]-t[1])*(len(face)+t[0]-t[2]))
                    row = [2, k, face[i], face[j], face[l], *coefficients(len(face), i,j,l,face.index(k))]
                    checks = [(w,dist[w]) for w in sorted(anchored-self.face_sets[fi])]
                    priority = 2, len(checks), len(anchored), -k
                else:
                    face_pairs = [self.face_sets[t] for t in self.stars[k]
                                  if len(anchored & self.face_sets[t]) >= 2]
                    def rank(tri):
                        return (sum(y in self.distances[x] for x,y in combinations(tri,2)),
                                sum(x in f for f in face_pairs for x in tri), tuple(-x for x in tri))
                    triangle = max(combinations(sorted(anchored),3), key=rank)
                    x,y,z = sorted(triangle, key=lambda j:-sum(w in self.distances[j] for w in triangle))
                    row = [3,k,x,y,z,dist[x],dist[y],dist[z],
                           self.distances[x].get(y,0),self.distances[x].get(z,0),self.distances[y].get(z,0)]
                    checks = [(w,dist[w]) for w in sorted(anchored-set(triangle))]
                    priority = 1, len(checks), sum(bool(r) for r in row[-3:]), -k
                options.append((priority,row,checks,fi))
            if not options:
                break
            _, row, checks, fi = max(options,key=lambda t:t[0])
            attach(row, checks, fi)
            known.add(row[1])
            splits += row[0] == 3
            score += len(checks)/(1+splits)**1.7
        return score, steps, tuple(sorted(self.indices[i] for i in constraints))

    def plans(self, count):
        seeds = set()
        for uses in self.edges.values():
            for a,b in combinations(sorted(uses, reverse=True),2):
                if len(self.face_sets[a] & self.face_sets[b]) == 2:
                    seeds.add((a,b))
        ranked = sorted(((self.score_seed(a,b),a,b) for a,b in seeds),reverse=True)
        plans = []
        for _, a,b in ranked[:2*count]:
            score,steps,supported = self.build(a,b)
            plans.append((score, steps, self.indices[a], self.indices[b], supported))
        return sorted(plans, reverse=True)[:count]
