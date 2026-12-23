"""Exact local vertex links, two-ended edge bounds, and marked collar orbits."""

from functools import lru_cache
from itertools import product
from math import lcm

from face_cycle import canonical, exposed_interval, marked_graph, reduce_links


def inventory(states, successors):
    n = states[0][0]
    reflected = [states.index((w[0], *w[:0:-1])) for w in states]

    def visit(path):
        if len(path) == n:
            if path[0] in successors[path[-1]]:
                rev = tuple(reflected[i] for i in reversed(path))
                if all(path <= q[i:] + q[:i] for q in (path, rev) for i in range(n)):
                    yield path
            return
        for j in successors[path[-1]]:
            if j >= path[0]:
                yield from visit(path + (j,))

    for i in range(len(states)):
        yield from visit((i,))


def link_domain(n):
    reduced = n in (8, 10)
    sizes = [s for s in range(3, n + 1) if not reduced or s not in (7, 9)]
    scale = lcm(*sizes)
    angles = {s: scale - 2 * scale // s for s in sizes}
    links = {canonical(w) for d in (3, 4, 5) for w in product(sizes, repeat=d)
             if 2 * max(angles[x] for x in w) < sum(angles[x] for x in w) < 2 * scale}
    if reduced:
        links, _ = reduce_links(links)
    links = sorted(links, key=lambda w: (len(w), w))
    return dict(n=n, reduced_links=reduced, sizes=sizes, scale=scale,
                vertex_bound=4*scale // min(2*scale-sum(angles[v] for v in w) for w in links),
                links=links)


def domain(n):
    data = link_domain(n)
    states, _, edges = marked_graph(data['links'], n)
    successors = [[j for j in range(len(states)) if mask >> j & 1] for mask in edges]
    data.update(states=states, cycles=list(inventory(states, successors)))
    return data


@lru_cache(None)
def interval(n, p, rest):
    return exposed_interval(n, p, rest)


def prepare_tables(work, data):
    oriented = sorted({w[i:]+w[:i] for link in data['links'] for w in (link, link[::-1])
                       for i in range(len(w))})
    indices = {w: i for i, w in enumerate(oriented)}
    tmp = work / 'domain.txt.tmp'
    with tmp.open('w') as f:
        print(data['scale'], len(oriented), file=f)
        for w in oriented:
            print(len(w), *w, file=f)
        for w in oriented:
            left = interval(*w[:2], w[2:])
            row = []
            for o in oriented:
                if w[:2] != o[1::-1]:
                    row.append(0)
                    continue
                right = interval(*w[:2], o[2:])
                row.append(int(max(left[0], right[0]) <= min(left[1], right[1])))
            print(*row, file=f)
        print(len(data['cycles']), file=f)
        for root in data['cycles']:
            print(*(indices[data['states'][i]] for i in root), file=f)
    tmp.replace(work / 'domain.txt')
