"""All local ways to split a parent vertex along a new edge.

Slots around v alternate rays v->u and sectors. Two slots are cut.
The intervening open arc goes to copy 0 and the rest to copy 1.
All comparisons including the choice of side of a square root are exact.
"""

from collections import defaultdict
from itertools import combinations, product
from typing import NamedTuple

from sources import PHI, Q, cross, dot, q, sub


def variants(w):
    return {v[i:] + v[:i] for v in (w, w[::-1]) for i in range(len(w))}


ORDINARY = set().union(
    *(
        variants(tuple(map(int, s)))
        for s in ("555", "566", "5363", "5353", "5533", "53333", "4435")
    )
)
APEX = (3,) * 5
COS = {3: Q(1, 2), 4: Q(0), 6: Q(-1, 2)}
COMPLEMENT = {3: 6, 4: 4, 6: 3}


def times(k, x):
    return tuple(k * v for v in x)


def two_edges(u, v, a, b):
    # Unit rays u,v impose <u,w>=a, <v,w>=b on the new edge.
    t = dot(u, v)
    den = 1 - t * t
    assert den > 0
    x = times((a - t * b) / den, u)
    y = times((b - t * a) / den, v)
    p = tuple(i + j for i, j in zip(x, y))
    r = (1 - dot(p, p)) / den
    if r < 0:
        return
    if not r:
        yield p
        return
    # Exact square roots in the source fields. An unknown radicand
    # must stop the program rather than eliminate a possible opening.
    k = next((x for x in ROOTS if x * x == r), None)
    if k is None:
        raise ArithmeticError((t, a, b, r))
    z = times(k, cross(u, v))
    yield sub(p, z)
    yield sub(p, times(-1, z))


ROOTS = (2 / (PHI + 2), 2 - 2 / (PHI + 2), 2 * PHI / q)


class State(NamedTuple):
    slots: dict  # face -> copies at incoming and outgoing rays
    marks: dict  # neighbor -> strip and transverse vector
    tips: tuple  # triangle indices


def geometry(faces, coords):
    normals = []
    turns = defaultdict(dict)
    for f, (vs, ws) in enumerate(faces):
        x, y, z = (coords[i] for i in vs[:3])
        normals.append(cross(sub(y, x), sub(z, x)))
        for i, v in enumerate(vs):
            turns[v][vs[(i + 1) % len(vs)]] = (f, ws[i], vs[i - 1])
    return normals, turns


def local(v, faces, coords, normals, turns, pent):
    # fs[i] contains v->u[i], with u[i+1] the predecessor of v in that face.
    u, fs, labs = [], [], []
    w = min(turns[v])
    while w not in u:
        u.append(w)
        f, a, w = turns[v][w]
        fs.append(f)
        labs.append(a)
    n = len(u)
    assert w == u[0] and len(turns[v]) == n
    if tuple(labs) in ORDINARY or tuple(labs) == APEX:
        yield State({f: (0, 0) for f in fs}, {}, ())
    if labs.count(5) < 2:
        return
    rays = [sub(coords[i], coords[v]) for i in u]
    assert all(dot(r, r) == 1 for r in rays)
    slots = []
    for i, f in enumerate(fs):
        if pent[u[i]] >= 2:
            slots.append(2 * i)
        if len(faces[f][0]) == 3 and all(pent[t] for t in faces[f][0]):
            slots.append(2 * i + 1)

    for lo, hi in combinations(slots, 2):
        cuts = (lo, hi)
        side = lambda j: 0 if lo < j < hi else 1
        pairs = {
            f: (
                (side((2 * i + 2) % (2 * n)), side(2 * i))
                if (2 * i + 1 in cuts)
                else (side(2 * i + 1),) * 2
            )
            for i, f in enumerate(fs)
        }
        inner = tuple(labs[i] for i in range(n) if lo < 2 * i + 1 < hi)
        outer = tuple(labs[i % n] for i in range(hi // 2 + (hi % 2), n + lo // 2))
        if 5 not in inner or 5 not in outer:
            continue
        tips = tuple(fs[j // 2] for j in cuts if j % 2)
        for a, b in product(*[((6,) if j % 2 else (3, 4, 6)) for j in cuts]):
            if (a,) + inner + (b,) not in ORDINARY:
                continue
            aa, bb = (6 if j % 2 else COMPLEMENT[t] for j, t in ((lo, a), (hi, b)))
            if (bb,) + outer + (aa,) not in ORDINARY:
                continue
            targets = []
            strips = []
            for j, t in ((lo, a), (hi, b)):
                k = j // 2
                if j % 2:
                    d = sub(rays[(k + 1) % n], rays[k])
                    targets.append(d if side(2 * k) == 0 else times(-1, d))
                else:
                    strips.append((k, t))
            if targets:
                if any(z != targets[0] for z in targets):
                    continue
                if any(dot(targets[0], rays[k]) != COS[t] for k, t in strips):
                    continue
                candidates = [targets[0]]
            else:
                candidates = two_edges(rays[lo // 2], rays[hi // 2], COS[a], COS[b])
            for direction in candidates:
                # Strict support of each surviving face at the opposite copy.
                if not all(
                    (x == 0 if i != j else (x < 0 if i == 0 else x > 0))
                    for f, (i, j) in pairs.items()
                    for x in (dot(direction, normals[f]),)
                ):
                    continue
                marks = {}
                for k, t in strips:
                    # Orient the strip by the surviving face on its long side.
                    i, j = sorted((v, u[k]))
                    left = fs[k] if i == v else fs[k - 1]
                    left_copy = pairs[left][1 if v == i else 0]
                    long_left = (t == 3) == (left_copy == 0)
                    strip = (
                        (i, j, "R") if t == 4 else ((i, j, "Z") if long_left else (j, i, "Z"))
                    )
                    # Orthogonal component from the left face to the right face.
                    perp = sub(direction, times(COS[t], rays[k]))
                    marks[u[k]] = (strip, times(-1, perp) if left_copy else perp)
                yield State(pairs, marks, tips)


def domains(faces, coords):
    normals, turns = geometry(faces, coords)
    pent = {v: sum(t[1] == 5 for t in row.values()) for v, row in turns.items()}
    return {v: list(local(v, faces, coords, normals, turns, pent)) for v in turns}
