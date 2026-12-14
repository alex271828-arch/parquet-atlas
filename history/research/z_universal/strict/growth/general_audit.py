"""Directed replay of recorded masks. This routine reads archive data only for comparison.

Each ancestor is recomputed by contraction. For its recorded edge and
tip choices, fill the disks again, join and compare the full child.
This is a validation of the inverse rule, not enumeration from scratch.
"""

from collections import Counter, defaultdict
import json
from open_vertices import BASE, check, allowed_fans, key, passes, quotient
from opening_scope import category, read
from general_disks import bound, local, expand
from general_join import decorate


def inspect(fs, zero, code, target, allowed):
    parent = quotient(fs, zero)
    check(key(parent) == code)
    rep = {x: x for vs, _ in fs for x in vs}
    for x, y in zero:
        a, b = rep[x], rep[y]
        rep = {i: (a if j == b else j) for i, j in rep.items()}
    rows = defaultdict(dict)
    face_id = {}
    for i, (vs, w) in enumerate(parent):
        for j, v in enumerate(vs):
            rows[v][vs[(j + 1) % len(vs)]] = (i, w[j], vs[j - 1])
        face_id[frozenset(vs)] = i
    bank = {}
    reverses = {}
    tips = defaultdict(list)
    polygons = defaultdict(list)
    for vs, w in fs:
        q = [rep[x] for x in vs]
        if len(set(q)) == 1:
            polygons[q[0]].append((vs, w))
            continue
        for i, a in enumerate(vs):
            j = (i + 1) % len(q)
            b = vs[j]
            v, u = q[i], q[j]
            if len(set(q)) >= 3:
                if v == u:
                    tips[v].append(face_id[frozenset(q)])
                else:
                    bank[v, u] = (a, b)
            elif v != u:
                reverses[b, a] = (vs[(j + 1) % 4], vs[i - 1], w[j], w[i])
    strips = defaultdict(dict)
    for (v, x), (a, b) in bank.items():
        if x < v:
            continue
        p, q, t, u = [a], [b], [], []
        while (a, b) in reverses:
            a, b, c, d = reverses[a, b]
            p.append(a)
            q.append(b)
            t.append(c)
            u.append(d)
            check(len(p) <= 15)
        check((b, a) == bank[x, v])
        if t:
            strips[v][x] = (p, t)
            strips[x][v] = (q, u)
    sizes = Counter(rep.values())
    selected = {}

    def matches(v, row, s):
        assign = {}
        for x, (i, t, y) in row.items():
            a, b = s.slots[i]
            if assign.setdefault(a, bank[y, v][1]) != bank[y, v][1]:
                return False
            if assign.setdefault(b, bank[v, x][0]) != bank[v, x][0]:
                return False
        for x, (p, t) in strips[v].items():
            q, u = s.strips.get(x, ((), ()))
            if tuple(t) != u:
                return False
            for i, z in zip(q, p):
                if assign.setdefault(i, z) != z:
                    return False
        if len(set(assign.values())) != len(assign):
            return False
        # An interior copy is not pinned by the old slots or strips.
        # Enumerate its residual numbering independently.
        from itertools import permutations

        def word(vs, w):
            r = tuple(zip(vs, w))
            return min(r[i:] + r[:i] for i in range(len(r)))

        goal = sorted(word(p, w) for p, w in polygons[v])
        off = sorted(set(range(s.size)) - set(assign))
        remain = sorted({i for i, r in rep.items() if r == v} - set(assign.values()))
        for order in permutations(remain):
            current = {**assign, **dict(zip(off, order))}
            if sorted(word([current[i] for i in p], w) for p, w in s.area) == goal:
                return True
        return False

    for v, row in rows.items():
        check(sizes[v] <= bound([t for i, t, y in row.values()]))
        condition = (
            {x: t for x, (p, t) in strips[v].items()},
            tips[v],
            sum(len(p) == 5 for p, w in polygons[v]),
        )
        for s in local(v, parent, row, sizes, condition=condition):
            if s.size == sizes[v] and matches(v, row, s):
                check(decorate(v, row, s, allowed) is not None)
                selected[v] = s
                break
        else:
            raise ArithmeticError(("lost disk", v, row, condition, polygons[v]))
    f, z = expand(parent, selected)
    check(key(f) == target and key(quotient(f, z)) == code)
    check(passes(f, allowed))
    return max(sizes.values())


def run():
    allowed = allowed_fans()
    data = {r["code"]: r["faces"] for r in read("elementary-maps.jsonl")}
    counts = Counter()
    maxima = Counter()
    for j, rec in enumerate(read("elementary-steps.jsonl"), 1):
        fs = data[rec["child"]]
        zero = set(map(tuple, rec["zero"]))
        try:
            m = inspect(fs, zero, rec["parent"], rec["child"], allowed)
        except Exception:
            print("failed replay", j)
            raise
        maxima[m] += 1
        counts[category(fs, rec)] += 1
    report = dict(
        scope="Conditional replay of archived elementary masks",
        masks=sum(counts.values()),
        by_category=counts,
        by_maximum_fiber=dict(sorted(maxima.items())),
    )
    print(report)
    out = BASE / "terminal-growth/general"
    out.mkdir(parents=True, exist_ok=True)
    (out / "replay.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    run()
