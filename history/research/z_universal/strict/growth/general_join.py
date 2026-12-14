"""Join vertex disks exactly, with angular tests on each interface.

Each old face gets a table of all allowed cyclic words at its corners.
A triangle may instead use one of the three ways to combine two 120
degree corners of a trapezoid into one old 60 degree sector. Across an
old edge the two lists of strip ends must have the same length and the
corresponding end words must form an admissible quadrilateral. The
rectangle and parallelogram cases both keep their full cyclic words.

A table row survives propagation if every incident vertex has an
available option on that row. After propagation, branch on one
vertex with the fewest remaining choices. This retains every possible
completion because its actual words always witness every constraint.
"""

from collections import defaultdict
from typing import NamedTuple

from general_disks import SUPPLEMENT, local, bound


class Option(NamedTuple):
    fan: object
    slots: dict
    strips: dict
    apices: int


def face_tables(allowed):
    tables = defaultdict(set)
    for words in allowed:
        q = "".join(w[0] for w in words)
        tables[q].add(tuple((w,) for w in words))
        if q == "6633":
            table = tables["333"]
            x = (words[:2], words[2:3], words[3:])
            for j in range(3):
                table.add(x[j:] + x[:j])
    return tables


def decorate(v, turn, s, allowed):
    """Read each corner star once, including internal vertices."""
    follow = {}

    def add(a, p, q, i):
        if (a, p) in follow:
            raise ValueError("repeated incoming ray")
        follow[a, p] = (q, str(i))
        return a, p

    slots = {}
    for x, (f, t, y) in turn.items():
        a, b = s.slots[f]
        # Bank 0 is traversed by the old low-to-high incidence.
        left = (y, 0 if y < v else len(s.marks.get(y, ())))
        right = (x, 0 if v < x else len(s.marks.get(x, ())))
        slots[f] = (
            (add(a, left, right, t),)
            if a == b
            else (add(a, left, b, 6), add(b, a, right, 6))
        )
    strips = {}
    for x, (banks, angles) in s.strips.items():
        L = []
        for j, t in enumerate(angles):
            a, b = banks[j : j + 2]
            if v < x:
                L.append((add(a, (x, j), b, t), add(b, a, (x, j + 1), SUPPLEMENT[t])))
            else:
                L.append((add(b, (x, j + 1), a, SUPPLEMENT[t]), add(a, b, (x, j), t)))
        strips[x] = L
    interior = [
        tuple(add(a, p[i - 1], p[(i + 1) % len(p)], w[i]) for i, a in enumerate(p))
        for p, w in s.area
    ]
    stars = {}
    seen = set()
    for start in follow:
        if start in stars:
            continue
        v0, x = start
        if v0 in seen:
            raise ValueError("disconnected link")
        seen.add(v0)
        rays = []
        word = ""
        while x not in rays:
            rays.append(x)
            x, t = follow[v0, x]
            word += t
        if start[1] != x:
            raise ValueError("broken rotation")
        for i, u in enumerate(rays):
            stars[v0, u] = word[i:] + word[:i]
    for p in interior:
        if tuple(stars[y] for y in p) not in allowed:
            return
    return Option(
        s,
        {f: tuple(stars[y] for y in p) for f, p in slots.items()},
        {
            x: tuple(tuple(stars[y] for y in pair) for pair in L)
            for x, L in strips.items()
        },
        sum(w=="33333" for w in stars.values())//5,
    )


def interfaces(fs, allowed, limit=15, keep_p=False):
    turns = {}
    for i, (vs, ws) in enumerate(fs):
        for j, v in enumerate(vs):
            turns.setdefault(v, {})[vs[(j + 1) % len(vs)]] = (i, ws[j], vs[j - 1])
    caps = {
        v: min(limit, bound([a for f, a, x in turn.values()], keep_p))
        for v, turn in turns.items()
    }
    rows = {}
    for v in sorted(turns, key=caps.get):
        row = turns[v]
        opt = []
        available = {
            x: {s.fan.marks.get(v, ()) for s in rows[x]} for x in row if x in rows
        }
        for fan in local(v, fs, row, caps, available=available, keep_p=keep_p):
            try:
                item = decorate(v, row, fan, allowed)
            except ValueError:
                continue
            if item is not None:
                opt.append(item)
        rows[v] = opt
        caps[v] = max((s.fan.size for s in opt), default=0)
    return rows


def joins(fs, allowed, table, limit=15, keep_p=False, options=None, residual=False):
    if options is None:
        options = interfaces(fs, allowed, limit, keep_p)
    pentagons=sum(len(w)==5 for _,w in fs)
    costs={}
    if keep_p and residual:
        for v,vs in options.items():
            cost=defaultdict(int)
            for i,t in enumerate(vs):
                cost[t.apices] |= 1<<i
            costs[v]=sorted(cost.items())
    by_slot = defaultdict(lambda: defaultdict(int))
    by_strip = defaultdict(lambda: defaultdict(int))
    for v, opts in options.items():
        for j, s in enumerate(opts):
            for f, t in s.slots.items():
                by_slot[f, v][t] |= 1 << j
            for x, t in s.strips.items():
                by_strip[v, x][t] |= 1 << j
    for (x, y), words in by_strip.items():
        words[()] = ((1 << len(options[x])) - 1) ^ sum(words.values())
    constraints = []
    for f, (vs, w) in enumerate(fs):
        p = [by_slot[f, v] for v in vs]
        rows = []
        for pattern in table["".join(map(str, w))]:
            masks = tuple(a.get(k, 0) for a, k in zip(p, pattern))
            if all(masks):
                rows.append(masks)
        if not rows:
            return
        constraints.append((vs, rows))
    for x, y in list(by_strip):
        if (y, x) not in by_strip:
            by_strip[y, x][()] = (1 << len(options[y])) - 1
    for (x, y), P in by_strip.items():
        if y < x:
            continue
        Q = by_strip[y, x]
        rows = []
        for a, mask in P.items():
            flags = 0
            for b, m in Q.items():
                if len(a) == len(b) and all(p + q in allowed for p, q in zip(a, b)):
                    flags |= m
            if flags:
                rows.append((mask, flags))
        if not rows:
            return
        constraints.append(((x, y), rows))
    at = defaultdict(set)
    supports = []
    for i, (vs, rows) in enumerate(constraints):
        links = []
        for v, column in zip(vs, zip(*rows)):
            at[v].add(i)
            groups = defaultdict(int)
            for j, mask in enumerate(column):
                groups[mask] |= 1 << j
            links.append(tuple(groups.items()))
        supports.append(links)

    # The masks in one group concern all table rows having the same
    # allowed options at v. A row remains iff every variable in it has
    # at least one option. No independence of strips is assumed.
    def visit(domains, dirty):
        while dirty:
            i = dirty.pop()
            vs, rows = constraints[i]
            active = (1 << len(rows)) - 1
            for v, groups in zip(vs, supports[i]):
                matching = 0
                for mask, flags in groups:
                    if domains[v] & mask:
                        matching |= flags
                active &= matching
                if not active:
                    return
            for v, groups in zip(vs, supports[i]):
                new = 0
                for mask, flags in groups:
                    if flags & active:
                        new |= mask
                new &= domains[v]
                if new != domains[v]:
                    domains[v] = new
                    dirty.update(at[v] - {i})
        if costs:
            lo=hi=pentagons
            for v,groups in costs.items():
                lo+=next(a for a,mask in groups if domains[v]&mask)
                hi+=next(a for a,mask in reversed(groups) if domains[v]&mask)
            if hi<3 or lo>9:return
        sel = min(
            (v for v, x in domains.items() if x & (x - 1)),
            default=None,
            key=lambda v: domains[v].bit_count(),
        )
        if sel is None:
            yield {v: options[v][x.bit_length() - 1].fan for v, x in domains.items()}
            return
        x = domains[sel]
        while x:
            q = x & -x
            x -= q
            child = domains.copy()
            child[sel] = q
            yield from visit(child, at[sel].copy())

    init = {v: (1 << len(t)) - 1 for v, t in options.items()}
    if all(init.values()):
        yield from visit(init, set(range(len(constraints))))
