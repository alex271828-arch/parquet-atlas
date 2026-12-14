"""Elementary openings at a vertex by filling the outer walk of the collapsed graph.

The hole is a directed cycle of temporary vertices, each carrying an
interval of already present angles in the order of the old vertex.
Peeling the selected edge either attaches a whole face or identifies
the edge with a second side of this hole. Interior and repeated
boundary vertices therefore require no separate graph templates.

Completeness. The disappearing edges above one vertex of the parent
form a connected plane graph. The entire disappearing faces are its
bounded regions, and the outer boundary walk has a side for each
strip endpoint and each cut triangle. Each old ray is replaced by a
linearly ordered list of parallel banks, all on distinct copies of
this vertex. Each old sector stays intact or, in a triangle, splits
into a pair of 120-degree corners. These are exactly the outer walks
constructed in local().

For the chosen hole edge, its opposite side is already on the walk
or belongs to a hitherto unvisited face. In the first case pairing
those sides divides the hole into two subholes, possibly with one
or both reduced to a completed vertex. In the other case expose the
other sides of the face, using temporary vertices. Repeated vertices
are kept as distinct corners until the corresponding sides are glued.
This is cutting a disk along one edge or one face at a time. It
also enumerates graphs with a bridge or an interior vertex.

Write h for the remaining defect charge and j for the visible
pentagon corners. On a hole of length B with k pentagons still to
add, the sum of the final vertex charges is h-2k and pentagon
incidences sum to j+5k. Every closed star has nonnegative charge
and spends at least one unit of charge or pentagon incidence.
Thus m <= h+j+3k. Euler gives B+sum(face arity-2)=2(m-1).
Attaching a face strictly increases B, and pairing decreases the
allowed size of each recursive subproblem. There is no empirical
size cutoff. The optional condition is only for directed replay.
"""

from functools import lru_cache
from itertools import product, combinations
from typing import NamedTuple

from open_vertices import WORDS, SUPPLEMENT, valid, check

FACES = tuple(w for n in (3, 4, 5) for w in WORDS[n])
H_COST = {3: 2, 4: 3, 5: 4, 6: 4}
ALL = {w for n in (3, 4, 5) for w in product((3, 4, 5, 6), repeat=n) if valid(w)}
PREFIX = {w[:j] for w in ALL for j in range(1, len(w) + 1)}
COST = {w: sum(H_COST[a] for a in w) for w in PREFIX}
COUNT = {w: w.count(5) for w in PREFIX}


# Distinct pending corners of cost > 6 cannot belong to the same
# final vertex, whose total cost is at most 12. Charge their minimum
# possible h now. This bound also works inside the disk recursion.
MIN_H = {z: min(12-COST[w] for w in ALL if w[:len(z)]==z)
         if COST[z]>6 else 0 for z in PREFIX}


def boundary_choices(cuts, core, h, ks, choices):
    # At the j-th step the j-1 corner becomes known. Avoid enumerating
    # a Cartesian product of strip labels when this prefix is impossible.
    n=len(cuts)
    rows=[]
    for j,c in enumerate(core):
        opts={}
        for u in choices[j]:
            pairs=[]
            for t in choices[(j+1)%n]:
                b=6 if cuts[(j+1)%n]%2 else SUPPLEMENT[t]
                w=(u,)+c+(b,)
                if w in MIN_H:
                    pairs.append((t,w,MIN_H[w]))
            opts[u]=pairs
        if not any(opts.values()):return
        rows.append(opts)
    bound=h-2*min(ks)
    seq=[0]*n
    W=[None]*n

    def extend(j,cost):
        for t,w,fee in rows[j][seq[j]]:
            if cost+fee>bound: continue
            W[j]=w
            if j==n-1:
                if t==seq[0]:
                    yield tuple(seq),tuple(W),h-cost-fee
            else:
                seq[j+1]=t
                yield from extend(j+1,cost+fee)
    for t in choices[0]:
        seq[0]=t
        yield from extend(0,0)


def charge(W):
    # h = (total defect of the hole - 12*number of visible
    # pentagon corners)/30. Each new pentagon uses two units.
    return 12 + 6 * len(W) - sum(COST[w] for w in W)


def measure(W):
    h = charge(W)
    j = sum(COUNT[w] for w in W)
    # 2(m-1) = boundary length + sum(arity-2).
    # m <= h+j+3k. Hence sum(arity-2) <=2(h+j-1)-B+6k.
    return h, j, 2 * (h + j - 1) - len(W) + 6 * (h // 2)


@lru_cache(maxsize=150000)
def fillings(W, limit, remaining):
    """Return (vertex classes of the hole, interior faces, vertices used).
    The vertex limit can be decreased for controls. Vertices are
    numbered from zero separately inside each returned disk.
    """
    B = len(W)
    h, j, budget = measure(W)
    if h < 2 * remaining or budget < 0 or B + 3 * remaining > 2 * (limit - 1):
        return ()
    limit = min(limit, h + j + 3 * remaining)
    budget = 2 * (limit - 1) - B - 3 * remaining
    if budget < 0 or limit < (0, 5, 8, 9)[remaining]:
        return ()
    # An unfinished corner whose cost exceeds 6 is unique at
    # that vertex among corners of cost > 6.
    if sum(COST[z] > 6 for z in W) > limit:
        return ()
    if sum(MIN_H[w] for w in W)>h-2*remaining:
        return ()
    # Pick a fixed side with little room left on its ends.
    k = max(range(B), key=lambda i: (COST[W[i]] + COST[W[i - 1]], COST[W[i]]))
    a = (k - 1) % B
    w = W[a:] + W[:a]
    out = []

    def emit(vs, fs, m):
        if m <= limit:
            out.append((vs[-a:] + vs[:-a], fs, m))

    # Pair side 0->1 to r->r+1. The two remaining subholes
    # share no vertices. A subhole of length zero closes one star.
    def split(U, p):
        if len(U) == 1:
            if U[0] in ALL and not p:
                return (((0,), (), 1),)
            return ()
        if len(U) == 2:
            return ()  # an unfilled monogon
        start = U[-1] + U[0]
        if start not in PREFIX:
            return ()
        return fillings((start,) + U[1:-1], limit - 1, p)

    for r in range(1, B):
        for lp in range(remaining + 1):
            left = split(w[1 : r + 1], lp)
            if not left:
                continue
            right = split(w[r + 1 :] + w[:1], remaining - lp)
            for v, f, m in left:
                for q, g, n in right:
                    if n + m > limit:
                        continue
                    y = tuple(i + m for i in q)
                    path = (
                        (y[0],)
                        + v
                        + ((v[0],) if r > 1 else ())
                        + (y if B - r > 1 else ())
                    )
                    check(len(path) == B)
                    emit(
                        path,
                        f + tuple((tuple(i + m for i in p), a) for p, a in g),
                        n + m,
                    )
    # If the other side of the selected edge is unseen, attach
    # that face. Old incidences elsewhere are identified by later
    # pairs. Two coincident vertices of the same polygon are illegal.
    for face in FACES:
        n = len(face)
        if n > limit or (n != 5 and n - 2 > budget) or (n == 5 and not remaining):
            continue
        u = w[0] + face[:1]
        v = face[1:2] + w[1]
        if u not in PREFIX or v not in PREFIX:
            continue
        U = (u,) + tuple((a,) for a in face[:1:-1]) + (v,) + w[2:]
        for q, f, m in fillings(U, limit, remaining - (n == 5)):
            polygon = q[:1] + q[n - 1 : 0 : -1]
            if len(set(polygon)) != n:
                continue
            emit(q[:1] + q[n - 1 :], ((polygon, face),) + f, m)
    return tuple(out)


def bound(word, keep_p=False):
    h = 12 - sum(H_COST[a] for a in word)
    j = word.count(5)
    return h+j if keep_p else h + j + 3 * (h // 2)


class Fan(NamedTuple):
    slots: dict
    marks: dict
    tips: tuple
    strips: dict
    area: tuple
    size: int


def local(v, faces, turn, limits, *, condition=None, available=None, keep_p=False, shard=(0,1)):
    rays, fs, labs = [], [], []
    x = min(turn)
    while x not in rays:
        rays.append(x)
        f, t, x = turn[x]
        fs.append(f)
        labs.append(t)
    n = len(fs)
    check(x == rays[0] and n == len(turn))
    if shard[0]==0:
        yield Fan({f: (0, 0) for f in fs}, {}, (), {}, (), 1)
    m = limits[v]
    h = 12 - sum(H_COST[a] for a in labs)
    if m < 2:
        return
    # Strip banks are distinct copies at each end. Two banks from
    # a single copy would produce two edges on the very same ray.
    caps = tuple(min(m, limits[x]) - 1 for x in rays)
    seats = tuple(i for i, f in enumerate(fs) if len(faces[f][0]) == 3)
    available = available or {}
    by_length = {}
    for x in rays:
        if x in available:
            by_length[x] = {len(t) for t in available[x]}
    rows = product(*(range(t + 1) for t in caps))
    if condition is not None:
        fixed, tipped, pentagons = condition
        counts = tuple(len(fixed.get(x, ())) for x in rays)
        check(all(c <= t for c, t in zip(counts, caps)))
        rows = (counts,)
    for number,counts in enumerate(rows):
        if number%shard[1]!=shard[0]:continue
        if any(
            y in by_length and num not in by_length[y] for y, num in zip(rays, counts)
        ):
            continue
        for size in range(len(seats) + 1):
            B = sum(counts) + size
            if B < 2:
                continue
            # k complete pentagons need at least 5, 8 or 9 distinct
            # vertices. A pair of faces shares at most two vertices.
            ks = []
            for k in range(1 if keep_p else h // 2 + 1):
                top = min(m, h + labs.count(5) + 3 * k)
                if top < (0, 5, 8, 9)[k] or B + 3 * k > 2 * (top - 1):
                    continue
                if k == 1 and top == 5 and B != 5:
                    continue
                ks.append(k)
            if not ks:
                continue
            for T in combinations(seats, size):
                cuts = sorted(
                    [2 * i for i in range(n) for _ in range(counts[i])]
                    + [2 * i + 1 for i in T]
                )
                side = [(sum(c < 2 * i + 1 for c in cuts) - 1) % B for i in range(n)]
                core = [
                    tuple(labs[i] for i in range(n) if i not in T and side[i] == j)
                    for j in range(B)
                ]
                if any(len(c) > 3 for c in core):
                    continue
                endpoints = {
                    x: tuple((j - 1) % B for j, k in enumerate(cuts) if k == 2 * i)
                    + (side[i],)
                    for i, x in enumerate(rays)
                    if counts[i]
                }
                deck = {x: (js[::-1] if v < x else js) for x, js in endpoints.items()}
                tips = tuple(fs[i] for i in T)
                if condition is not None and set(tips) != set(tipped):
                    continue
                choices = [(6,) if k%2 else (3,4,6) for k in cuts]
                for x in deck:
                    if x not in available:continue
                    positions=deck[x][:-1] if v<x else deck[x][1:]
                    marks=[z for z in available[x] if len(z)==len(positions)]
                    for col,j in enumerate(positions):
                        choices[j]=tuple(t for t in choices[j] if any(min(t,SUPPLEMENT[t])==z[col] for z in marks))
                if condition is not None:
                    raw = []
                    for i, x in enumerate(rays):
                        values = fixed.get(x, ())
                        raw.extend(
                            values[::-1] if v < x else [SUPPLEMENT[t] for t in values]
                        )
                        if i in T:
                            raw.append(6)
                    choices=[(t,) for t in raw]
                for a,W,spare in boundary_choices(cuts,core,h,ks,choices):
                    if any(
                        x in available
                        and tuple(
                            min(a[j], SUPPLEMENT[a[j]])
                            for j in (deck[x][:-1] if v < x else deck[x][1:])
                        )
                        not in available[x]
                        for x in deck
                    ):
                        continue
                    b = tuple(6 if k % 2 else SUPPLEMENT[t] for k, t in zip(cuts, a))
                    for rem in ks if condition is None else (pentagons,):
                        if 2*rem>spare:continue
                        for p, area, num in fillings(W, m, rem):
                            if any(
                                len({p[i] for i in deck[x]}) != len(deck[x])
                                for x in deck
                            ):
                                continue
                            if any(p[j - 1] == p[j] for j in range(B)):
                                continue
                            slots = {
                                f: (
                                    (p[(side[i] + 1) % B], p[side[i]])
                                    if i in T
                                    else (p[side[i]],) * 2
                                )
                                for i, f in enumerate(fs)
                            }
                            strips = {}
                            marks = {}
                            for x, positions in deck.items():
                                bank = tuple(p[i] for i in positions)
                                angles = (
                                    tuple(a[i] for i in positions[:-1])
                                    if v < x
                                    else tuple(b[i] for i in positions[1:])
                                )
                                strips[x] = (bank, angles)
                                marks[x] = tuple(min(t, SUPPLEMENT[t]) for t in angles)
                            yield Fan(slots, marks, tips, strips, area, num)


def options(faces, max_size=15):
    turns = {}
    for f, (vs, ws) in enumerate(faces):
        for i, v in enumerate(vs):
            turns.setdefault(v, {})[vs[(i + 1) % len(vs)]] = (f, ws[i], vs[i - 1])
    limits = {
        v: min(max_size, bound([a for f, a, t in row.values()]))
        for v, row in turns.items()
    }
    return {v: list(local(v, faces, row, limits)) for v, row in turns.items()}


def expand(faces, row):
    offset = max(row) + 1
    out = []
    for f, (v, w) in enumerate(faces):
        vs, ws = [], []
        for i, x in enumerate(v):
            a, b = row[x].slots[f]
            vs.append(x + offset * a)
            if a != b:
                check(len(v) == 3)
                vs.append(x + offset * b)
                ws.extend((6, 6))
            else:
                ws.append(w[i])
        out.append((vs, ws))
    for x, s in row.items():
        for vs, w in s.area:
            out.append(([x + offset * k for k in vs], list(w)))
        for y, (p, t) in s.strips.items():
            if y <= x:
                continue
            q, u = row[y].strips[x]
            for i in range(len(t)):
                out.append(
                    (
                        [
                            y + q[i] * offset,
                            x + p[i] * offset,
                            x + p[i + 1] * offset,
                            y + q[i + 1] * offset,
                        ],
                        [u[i], t[i], SUPPLEMENT[t[i]], SUPPLEMENT[u[i]]],
                    )
                )
    zero = {
        tuple(sorted((x, y)))
        for vs, w in out
        for x, y in zip(vs, vs[1:] + vs[:1])
        if x % offset == y % offset
    }
    return out, zero
