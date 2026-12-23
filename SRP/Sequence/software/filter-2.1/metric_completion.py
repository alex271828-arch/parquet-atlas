"""Squared chords and affine distance completion for stage FDE."""
from functools import lru_cache
from collections import defaultdict
from deeper_support import intervals as I


@lru_cache(maxsize=9)
def _chords(n):
    return tuple(I.add(I.sq(x), I.sq(y)) for x,y in I.polygon(n)[:n//2+1])


def metric(faces):
    """Every pair of vertices of a regular face has a prescribed squared distance."""
    distances = defaultdict(dict)
    for face in faces:
        chords = _chords(len(face))
        for i, u in enumerate(face):
            for j in range(i+1, len(face)):
                v = face[j]
                expected = chords[min(j-i, len(face)-(j-i))]
                if v in distances[u]:
                    try:
                        expected = I.meet(expected, distances[u][v])
                    except I.Empty:
                        raise I.Empty("inconsistent_face_chords") from None
                distances[u][v] = distances[v][u] = expected
    return distances


def cross2(u, v):
    return I.sub(I.mul(u[0],v[1]), I.mul(u[1],v[0]))


def diff2(u, v):
    return I.sub(u[0],v[0]), I.sub(u[1],v[1])


@lru_cache(maxsize=16384)
def weights(n, a, b, c, j):
    """Barycentric weights of corner j for three distinct CCW corners a,b,c."""
    poly = I.polygon(n)
    u, v, w = (diff2(poly[k],poly[a]) for k in (b,c,j))
    area = cross2(u,v)
    if area[0] <= 0:
        return None
    return I.div(cross2(w,v),area), I.div(cross2(u,w),area)


def augment(faces, distances):
    """Tighten existing symmetric squared-distance bounds in place.

    On a circle, the squared distance to an arbitrary X is an affine function
    of the point on the circle, because its squared norm about the center is
    constant. Three regular face vertices therefore bound distances to all
    others. Zero distance between different labels violates proper embedding.
    """
    derived = 0
    vertices = tuple(sorted(distances))
    for sweep in range(3):
        changed = False
        for f in faces:
            if len(f)<4:
                continue
            corners = set(f)
            for x in vertices:
                if x in corners:
                    continue
                ds = distances[x]
                given = [i for i,v in enumerate(f) if v in ds]
                if len(given)<3:
                    continue
                a,b,c = given[:3]
                da = ds[f[a]]
                db,dc = I.sub(ds[f[b]],da), I.sub(ds[f[c]],da)
                for j,v in enumerate(f):
                    if j in (a,b,c):
                        continue
                    coeff = weights(len(f),a,b,c,j)
                    if coeff is None:
                        continue
                    bound = I.add(da,I.add(I.mul(coeff[0],db),I.mul(coeff[1],dc)))
                    prior = ds.get(v)
                    if prior is not None:
                        bound = max(prior[0],bound[0]), min(prior[1],bound[1])
                    if bound[1]<=0 or bound[1]<bound[0]:
                        raise I.Empty(f'inconsistent_completed_distance_{x}_{v}')
                    bound = max(0,bound[0]), bound[1]
                    if bound!=prior:
                        changed=True
                        derived += int(prior is None)
                        ds[v]=distances[v][x]=bound
        if not changed:
            break
    return dict(new_distances=derived, completion_sweeps=sweep+1)
