"""Necessary convex fold tests from rigid face patches and two shared directions."""
from collections import defaultdict
from itertools import combinations

from flint import arb

from parquet_pass_b_empty_decagons import cross, exterior_turn
from parquet_pass_b_pentagon_contacts import trihedral


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def neg(a):
    return tuple(-x for x in a)


def agrees(a, b):
    return all(x.overlaps(y) for x, y in zip(a, b))


def hinged_patches(t):
    folds = {}
    normals, axes, pieces = {}, {}, []
    for s in t.stars:
        if len(s) == 3:
            for i, d in enumerate(s):
                v = -trihedral(t.label[d], t.label[s[(i+1) % 3]], t.label[s[i-1]])
                if d in folds and not v.overlaps(folds[d]):
                    return None
                folds[d] = folds[t.twin[d]] = v

    def place(d, n, u, queue):
        f = t.fid[d]
        if f in normals:
            return agrees(normals[f] + axes[d], n + u)
        normals[f] = n
        queue.append(f)
        for _ in t.faces[f]:
            axes[d] = u
            d = t.follow[d]
            sn, cs = exterior_turn(t.label[d])
            u = tuple(cs*x+sn*y for x, y in zip(u, cross(n, u)))
        return True

    e = tuple(map(arb, (1, 0, 0)))
    for f, face in enumerate(t.faces):
        if f in normals:
            continue
        queue = []
        place(face[0], e[::-1], e, queue)
        for g in queue:
            for d in t.faces[g]:
                if d in folds:
                    cs = folds[d]
                    sn = (1-cs*cs).sqrt()
                    n, u = normals[g], axes[d]
                    other = tuple(cs*x-sn*y for x,y in zip(n,cross(n,u)))
                    if not place(t.twin[d], other, neg(u), queue):
                        return None
        pieces.append(set(queue))
    return pieces, normals, axes


def rigid_frame_components(t):
    """Return necessary frames; None means a proved incompatibility."""
    initial = hinged_patches(t)
    if initial is None:
        return None
    pieces, normals, axes = initial
    owner = {f:i for i,p in enumerate(pieces) for f in p}
    while True:
        pairs = defaultdict(list)
        for d, e in enumerate(t.twin):
            i, j = owner[t.fid[d]], owner[t.fid[e]]
            if i < j:
                pairs[i,j].append((d,e))
        joined = False
        for (i, j), shared in pairs.items():
            for (d,e),(q,r) in combinations(shared, 2):
                a, b, c, h = axes[d], neg(axes[e]), axes[q], neg(axes[r])
                ac, bh = dot(a,c), dot(b,h)
                if not ac.overlaps(bh):
                    return None
                A, B = cross(a,c), cross(b,h)
                scale = dot(B,B)
                if not (scale > arb('0.001') and dot(A,A) > arb('0.001')):
                    continue
                # Two common oriented ray directions fix a proper rotation. The
                # two transverse vectors in each of these bases have the same
                # squared norm |b x h|^2 in every compatible realization.
                a2 = tuple(x-ac*y for x,y in zip(c,a))
                b2 = tuple(x-bh*y for x,y in zip(h,b))

                def align(v):
                    x, y, z = dot(b,v), dot(b2,v)/scale, dot(B,v)/scale
                    return tuple(x*u+y*w+z*s for u,w,s in zip(a,a2,A))

                if any(not agrees(axes[u], neg(align(axes[v]))) for u,v in shared):
                    return None
                for f in pieces[j]:
                    owner[f] = i
                    normals[f] = align(normals[f])
                    for u in t.faces[f]:
                        axes[u] = align(axes[u])
                pieces[i].update(pieces[j])
                pieces[j].clear()
                joined = True
                break
            if joined:
                break
        if not joined:
            break
    for d,e in enumerate(t.twin):
        i, j = t.fid[d], t.fid[e]
        if d >= e or owner[i] != owner[j]:
            continue
        if not agrees(axes[d], neg(axes[e])):
            return None
        # Outward normal pairs must turn convexly about the oriented hinge.
        if dot(cross(normals[i], normals[j]), axes[d]) < 0:
            return None
    return [p for p in pieces if p], normals, axes
