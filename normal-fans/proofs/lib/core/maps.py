def _traverse(labels, following, twin, root, best):
    """Number darts on discovery, exploring the face successor before the twin."""
    index = [-1] * len(labels)
    index[root] = 0
    queue, rows = [root], []
    tied = best is not None
    for i, d in enumerate(queue):
        a, b = following[d], twin[d]
        for e in (a, b):
            if index[e] < 0:
                index[e] = len(queue)
                queue.append(e)
        row = (labels[d], index[a], index[b])
        if tied and row > best[i]:
            return best
        tied = tied and row == best[i]
        rows.append(row)
    return tuple(rows)


def canon(rows):
    k, n, o = zip(*rows)
    prev = {a: i for i, a in enumerate(n)}
    rev = [n[o[prev[d]]] for d in range(len(k))]
    v = min(k)
    best = None
    for a, b in [(n, o), (prev, rev)]:
        for d, x in enumerate(k):
            if x == v:
                best = _traverse(k, a, b, d, best)
    return best


def rings(n):
    seen = set()
    for i in range(len(n)):
        if i not in seen:
            c = []
            while i not in seen:
                c.append(i)
                seen.add(i)
                i = n[i]
            yield tuple(c)
