"""Orthogonal projections of the exact J61 parent and its opening for note.tex."""
from math import sqrt
from tripod import parent, open_tripod, realize
from reduce_maps import kind


def minus(x, y):
    return tuple(a-b for a, b in zip(x, y))


def cross(x, y):
    a, b, c = x
    s, t, u = y
    return b*u-c*t, c*s-a*u, a*t-b*s


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def unit(x):
    return tuple(t/sqrt(dot(x, x)) for t in x)


def projection(faces, xyz, view, right):
    up = unit(cross(view, right))
    points = {k: tuple(map(float, p)) for k, p in xyz.items()}
    xy = {x: (dot(p, right), dot(p, up)) for x, p in points.items()}
    left, lo = map(min, zip(*xy.values()))
    high, top = map(max, zip(*xy.values()))
    scale = 4.56/max(high-left, top-lo)
    print(r'\begin{tikzpicture}[line join=round,line cap=round,baseline=0pt]')
    print(r'\path[use as bounding box] (-2.36,-2.36) rectangle (2.36,2.36);')
    for v, w in faces:
        a, b, c = [points[t] for t in v[:3]]
        normal = unit(cross(minus(b, a), minus(c, a)))
        if dot(normal, view) < 1.e-8:
            continue
        tone = int(38 + 50*(1 - dot(normal, view)))
        fill = dict(T='bluegray', R='sea', P='sand', Z='amber')[kind(w)]
        if w == [3]*3 and isinstance(v[0], tuple) and len({t[0] for t in v}) == 1:
            fill, tone = 'coral', 98
        path = []
        for t in v:
            x, y = xy[t]
            path.append(f"({(x-(left+high)/2)*scale:.4f},{(y-(lo+top)/2)*scale:.4f})")
        print(r'\draw[draw=ink,line width=.62pt,fill=' + fill + f'!{tone}] '
              + '--'.join(path) + '--cycle;')
    print(r'\end{tikzpicture}')


if __name__ == "__main__":
    faces, xyz = parent("Dodecahedron", (0, 7, 9))
    body = open_tripod(faces, xyz)
    coords = realize(body, xyz)
    a, b, c = [tuple(map(float, coords[t])) for t in body[-1][0]]
    right = unit(minus(b, a))
    axis = unit(cross(right, minus(c, a)))
    up = unit(cross(axis, right))
    view = unit(tuple(t + .20*s for t, s in zip(axis, up)))
    projection(faces, xyz, view, right)
    print(r'\hspace{4mm}%')
    projection(body, coords, view, right)

    print(r'\hspace{4mm}%')
    side = unit(tuple(t - 2.0*s for t, s in zip(axis, up)))
    projection(body, coords, side, right)
