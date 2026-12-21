"""Generate the four infinite families and all their nonseries solid PP coarsenings."""

import json
import sys
from itertools import accumulate
from math import lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent

# Pryakhin's 19 mixed planar words in pass order, followed by A and Z.
MIXED = {
    "F": (5, 30, 6, 6, 30, 30, 6, 6, 30),
    "J30": (5, 30, 3, 30, 30, 3, 30),
    "O": (3, 30, 30, 6, 6, 30, 5, 30),
    "H": (3, 30, 5, 5, 5, 30),
    "Hp": (6, 6, 30, 5, 5, 5, 30),
    "w6": (6,) + (12,) * 10,
    "w7": (6, 6, 12, 12) * 2,
    "D": (6, 12, 12, 12, 12) * 2,
    "E": (6, 12, 12, 6) + (12,) * 6,
    "N": (6, 12, 12) * 3,
    "w11": (4, 12, 12, 4, 12, 12, 12, 12),
    "P": (3, 12, 4, 4, 12),
    "K": (6, 6, 12, 4, 4, 12),
    "G": (4, 12, 12, 4, 12, 6, 12),
    "S": (3, 12, 12) * 2,
    "W": (3, 12, 12, 6, 6, 12, 12),
    "B": (3, 6, 6, 6, 6),
    "A": (3, 6, 3, 6),
    "Z": (3, 3, 6, 6),
}


def necklace(w):
    return min(t[i:] + t[:i] for t in (w, w[::-1]) for i in range(len(t)))


MIXED_IDS = {necklace(w): k for k, w in MIXED.items()}


def support(word, m):
    """Active side directions of a closed figure on the m-direction compass."""
    assert all(m % k == 0 for k in word)
    positions = tuple(accumulate(m // k for k in word))
    assert positions[-1] == m
    return frozenset(v % m for v in positions)


def rim(m, directions):
    """Edge starts and labels of a planar section. Zero sides identify adjacent vertices."""
    slots = [j for j in range(m) if j in directions]
    gaps = [(j - slots[i - 1]) % m for i, j in enumerate(slots)]
    assert len(slots) >= 3 and all(0 < 2 * d < m and m % d == 0 for d in gaps)
    return tuple((a, m // d) for a, d in zip(slots, gaps))


def section(m, directions, level):
    walk = rim(m, directions)
    first = walk[0][0]
    vertex = [None] * m
    active = first
    for i in reversed(range(m)):
        if i in directions:
            active = i
        vertex[i] = level * m + active
    return vertex, [(vertex[j], k) for j, k in walk]


def prism(word):
    n = len(word)
    for a in range(2):
        yield [(i + n * a, k) for i, k in enumerate(word)]
    for i in range(n):
        j = (i + 1) % n
        yield [(i, 4), (j, 4), (j + n, 4), (i + n, 4)]


def strip(n, occupied):
    """Short bases q_j are positive exactly at occupied indices."""
    m = 2 * n
    a, lo = section(m, occupied | set(range(0, m, 2)), 0)
    b, hi = section(m, occupied | set(range(1, m, 2)), 1)
    yield lo
    yield hi
    for i in range(m):
        j = (i + 1) % m
        cycle = list(dict.fromkeys([a[i], a[j], b[j], b[i]]))
        labels = (3, 3, 6, 6) if i % 2 == 0 else (6, 6, 3, 3)
        if i not in occupied:
            labels = (3, 3, 3)
        yield list(zip(cycle, labels, strict=True))


def code(faces, canonical=False):
    """Encode consistently oriented faces. Canonicalization is optional for large n."""
    oriented = [tuple(f[::-1] if i == 0 else f) for i, f in enumerate(faces)]

    def rows(faces):
        labels = []
        edges = {}
        successor = []
        for f in faces:
            start = len(labels)
            for (a, k), (b, _) in zip(f, f[1:] + f[:1]):
                assert (a, b) not in edges
                edges[a, b] = len(labels)
                labels.append(k)
                successor.append(len(labels))
            successor[-1] = start
        assert len({a for a, b in edges}) + len(faces) == len(edges) // 2 + 2
        return tuple(
            (k, n, edges[b, a]) for (a, b), k, n in zip(edges, labels, successor)
        )

    def rooted(c, d):
        queue = [d]
        num = {d: 0}
        answer = []
        for d in queue:
            k, n, o = c[d]
            for i in (n, o):
                if i not in num:
                    num[i] = len(queue)
                    queue.append(i)
            answer.append((k, num[n], num[o]))
        assert len(queue) == len(c)
        return tuple(answer)

    first = rows(oriented)
    if not canonical:
        return first
    other = rows([t[::-1] for t in oriented])
    least = min(k for k, n, o in first)
    return min(
        rooted(c, d)
        for c in [first, other]
        for d, (k, _, _) in enumerate(c)
        if k == least
    )


def standard(n, canonical=False):
    """The four families, linear output size for each n >= 3."""
    if type(n) is not int or n < 3:
        raise ValueError("Order must be an integer at least 3")
    yield "prism", code(prism((n,) * n), canonical)
    for name, s in [
        ("antiprism", set()),
        ("one-cut", set(range(0, 2 * n, 2))),
        ("two-cut", set(range(2 * n))),
    ]:
        yield name, code(strip(n, s), canonical)


def mixed():
    """Each yielded record is a name, ambient order, direction set and canonical darts."""
    for label, word in MIXED.items():
        m = lcm(*word)
        yield f"prism-{label}", m, support(word, m), code(prism(word), True)
    for n in (3, 6):
        m = 2 * n
        yield f"strip{n}-segment", n, frozenset((0, n)), code(strip(n, {0, n}), True)
        for label, w in list(MIXED.items()) + [
            (f"C{k}", (k,) * k) for k in range(3, m)
        ]:
            if m % lcm(*w) or w == (n,) * n:
                continue
            indices = support(w, m)
            yield f"strip{n}-{label}", n, indices, code(strip(n, indices), True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if len(sys.argv) == 2:
        print(json.dumps(dict(standard(int(sys.argv[1]))), separators=(",", ":")))
    else:
        records = {
            name: dict(order=n, directions=sorted(active), darts=c)
            for name, n, active, c in mixed()
        }
        assert len(records) == len({c for name, n, active, c in mixed()}) == 40
        (HERE / "mixed.json").write_text(
            json.dumps(records, separators=(",", ":")) + "\n"
        )
        print("19 mixed prisms, 4 order-three and 17 order-six strips")
