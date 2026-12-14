"""Optional second test on the full face cycles, ignoring the parent matrix."""

from flint import fmpz_mat

from lengths import _positive


def direct_length_test(faces, zeros):
    """Rebuild the equations from the expanded faces. Only the new edges
    need positive increments. All others start at positive lengths.
    """
    roots = {}

    def root(e):
        path = []
        while e in roots:
            path.append(e)
            e = roots[e]
        for s in path:
            roots[s] = e
        return e

    def join(a, b):
        x, y = root(a), root(b)
        if x != y:
            roots[x] = y

    equations = []
    for vs, w in faces:
        n = len(vs)
        e = [tuple(sorted((v, vs[(i + 1) % n]))) for i, v in enumerate(vs)]
        if n == 3:
            join(e[0], e[1])
            join(e[1], e[2])
        elif n == 4 and w[0] == w[2]:
            join(e[0], e[2])
            join(e[1], e[3])
        elif n == 4:
            (j,) = [i for i in range(4) if w[i] == w[i - 1] == 3]
            join(e[j], e[j - 2])
            equations.append([(e[j - 1], 1, 0), (e[(j + 1) % 4], -1, 0), (e[j], -1, 0)])
        elif n == 5:
            # Successive unit directions obey d[i+1]=t*d[i]-d[i-1].
            # t=2 cos(72),  t*(a+b*t) = b+(a-b)*t.
            for first, second in [(1, 0), (0, 1)]:
                a, b = first, 0
                c, d = second, 0
                row = []
                for k in e:
                    row.append((k, a, b))
                    a, b, c, d = c, d, d - a, c - d - b
                assert (a, b, c, d) == (first, 0, second, 0)
                equations.append(row)
        else:
            raise ValueError(vs)
    z = {root(e) for e in zeros}
    if not z:
        return True
    active = {root(e) for row in equations for e, a, b in row}
    free = sorted(active - z)
    nonzero = sorted(z & active)
    ids = {v: i for i, v in enumerate(free + nonzero)}
    width = 2 * len(equations)
    mat = fmpz_mat(2 * len(free), width)
    fixed = [[0] * width for _ in range(2 * len(nonzero))]
    for i, row in enumerate(equations):
        for e, a, b in row:
            k = ids[root(e)]
            for j, l, value in ((0, 0, a), (0, 1, b), (1, 0, b), (1, 1, a - b)):
                if not value:
                    continue
                if k < len(free):
                    mat[2 * k + j, 2 * i + l] += value
                else:
                    fixed[2 * (k - len(free)) + j][2 * i + l] += value
    if not fixed:
        return True
    kernel, dim = mat.nullspace()
    if dim == 0:
        return True
    prod = fmpz_mat(fixed) * kernel
    columns = [tuple(int(prod[i, j]) for j in range(dim)) for i in range(len(fixed))]
    return _positive(tuple(sorted({c for c in columns if any(c)})))
