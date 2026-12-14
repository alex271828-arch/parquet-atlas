"""Parent symmetries on the marks specifying an opening."""


def symmetries(faces):
    # Compare the oriented parent with itself in each surface orientation.
    # A directed edge determines the image of every vertex by propagation.
    def table(d):
        step = {}
        for f, (vs, ws) in enumerate(faces):
            for j, v in enumerate(vs):
                step[v, vs[(j - d) % len(vs)]] = (vs[(j + d) % len(vs)], ws[j], f)
        return step

    left = table(1)
    root = next(iter(left))
    for d in (1, -1):
        right = left if d == 1 else table(-1)
        for target in right:
            vertices = dict(zip(root, target))
            sectors = {}
            seen = set()
            queue = [root]
            while queue:
                v, u = queue.pop()
                if (v, u) in seen:
                    continue
                seen.add((v, u))
                a, t, i = left[v, u]
                b, r, j = right[vertices[v], vertices[u]]
                if r != t or vertices.setdefault(a, b) != b or sectors.setdefault(i, j) != j:
                    break
                queue.extend([(v, a), (u, v)])
            else:
                if len(set(vertices.values())) == len(vertices):
                    assert len(seen) == len(left)
                    yield vertices, sectors, d


def image(item, perm):
    v, f, d = perm
    a, b, t = item
    if t == "T":
        return (f[a], v[b], t)
    x, y = v[a], v[b]
    if (t == "Z" and d < 0) or (t == "R" and x > y):
        x, y = y, x
    return (x, y, t)


class Orbits:
    def __init__(self, faces):
        self.perms = list(symmetries(faces))
        self.bits = {}
        self.images = {}
        self.seen = set()

    def first(self, tips, strips):
        # Each feature gets a bit. A mask specifies the complete split map.
        items = [(i, v, "T") for i, v in tips] + list(strips)
        for e in items:
            if e not in self.bits:
                self.bits[e] = 1 << len(self.bits)
        code = sum(self.bits[e] for e in items)
        if code in self.seen:
            return False
        if not items:
            self.seen.add(0)
            return True
        for e in items:
            if e not in self.images:
                col = []
                for g in self.perms:
                    h = image(e, g)
                    if h not in self.bits:
                        self.bits[h] = 1 << len(self.bits)
                    col.append(self.bits[h])
                self.images[e] = col
        self.seen.update(map(sum, zip(*(self.images[e] for e in items))))
        return True
