"""Coordinate and exterior-point Gram tests on closed rings of folded regular panels.

Adapted from the historic hexagon-discovery-chords triangle_belt/triangle_scan.
Every chord is evaluated for its actual polygon size. A capped cover is discarded.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from flint import arb, arb_mat, ctx

from .panel_plans import polygon


def oriented(face, u, v):
    start = face.index(u)
    step = 1 if face[(start+1)%len(face)] == v else -1
    if face[(start+step)%len(face)] != v:
        raise ValueError('Invalid belt boundary edge')
    return [face[(start+step*i)%len(face)] for i in range(len(face))]


def patterns(faces):
    edges, stars = defaultdict(set), defaultdict(set)
    for i,f in enumerate(faces):
        for j,u in enumerate(f):
            edges[frozenset((u,f[j-1]))].add(i)
            stars[u].add(i)
    for center,f in enumerate(faces):
        m = len(f)
        if any(len(stars[v]) != 4 for v in f):
            continue
        candidates = []
        for start in range(m):
            for step in (1,-1):
                base = [f[(start+step*k)%m] for k in range(m)]
                adjacent = [edges[frozenset((u,base[(j+1)%m]))]-{center} for j,u in enumerate(base)]
                if any(len(x)!=1 for x in adjacent):
                    continue
                sides = [next(iter(x)) for x in adjacent]
                rest = [stars[u]-{center,sides[j-1],sides[j]} for j,u in enumerate(base)]
                if any(len(x)!=1 for x in rest):
                    continue
                corners = [next(iter(x)) for x in rest]
                if len({center,*sides,*corners}) != 1+2*m:
                    continue
                key = tuple(len(faces[k]) for k in sides), tuple(len(faces[k]) for k in corners)
                candidates.append((key,base,sides,corners))
        if not candidates:
            continue
        key,base,sides,corners = min(candidates)
        rim = [oriented(faces[k],base[j],base[(j+1)%m])[2:] for j,k in enumerate(sides)]
        cap = [oriented(faces[k],base[j],rim[j-1][0]) for j,k in enumerate(corners)]
        if any(row[-1]!=rim[j][-1] for j,row in enumerate(cap)):
            continue
        labels = base+[v for row in rim for v in row]+[v for row in cap for v in row[2:-1]]
        if len(labels)==len(set(labels)):
            yield center,key,labels


def sqdist(p,q):
    delta = [x-y for x,y in zip(p,q)]
    return sum((v*v).nonnegative_part() for v in delta)


@lru_cache(128)
def chord(size, gap):
    if gap==1:
        return arb(1)
    x,y = polygon(size)[gap]
    return x*x+y*y


@lru_cache(32768)
def panel(size,i,level,cell,m):
    """Fold a side polygon about the ith unit edge of the CCW planar base."""
    (a,b),(x,y) = polygon(m)[i],polygon(m)[(i+1)%m]
    dx,dy = x-a,y-b
    angle = arb(2*cell+1,1)*arb.pi()/(1<<level)
    c,s = angle.cos(),angle.sin()
    return tuple((a+u*dx+v*dy*c,b+u*dy-v*dx*c,v*s) for u,v in polygon(size)[2:])


@lru_cache(131072)
def corner(left,right,cap,i,level,l,r,m):
    a = panel(left,(i-1)%m,level,l,m)[0]
    b = panel(right,i,level,r,m)[-1]
    return sqdist(a,b).overlaps(chord(cap,min(2,cap-2)))


def cover(key,depth):
    sizes,caps = key
    m = len(sizes)
    pending = [(0,(0,)*m)]
    leaves = set()
    budget = 160000 if m==3 else 20000
    while pending:
        level,cell = pending.pop()
        if level==depth:
            leaves.add(cell)
            if len(leaves)>4096:
                return None
            continue
        following = level+1
        # At the first split a global mirror intersects the retained half-circle.
        # Try all bits at every other split and prune only incompatible corners.
        parts = [(2*cell[0]+b,) for b in ((0,) if level==0 else (0,1))]
        for j in range(1,m):
            options=[]
            for partial in parts:
                for r in (2*cell[j],2*cell[j]+1):
                    budget-=1
                    if budget<0:
                        return None
                    if corner(sizes[j-1],sizes[j],caps[j],j,following,partial[-1],r,m):
                        options.append(partial+(r,))
            parts=options
        for row in parts:
            if corner(sizes[-1],sizes[0],caps[0],0,following,row[-1],row[0],m):
                pending.append((following,row))
    return leaves


def components(boxes,depth):
    while boxes:
        group=[boxes.pop()]
        for row in group:
            for j in range(len(row)):
                for direction in (-1,1):
                    adjacent=row[:j]+((row[j]+direction)%(1<<depth),)+row[j+1:]
                    if adjacent in boxes:
                        boxes.remove(adjacent)
                        group.append(adjacent)
        yield group


@lru_cache(128)
def distances(key):
    sizes,caps=key
    m=len(sizes)
    depth = 11 if m==3 else 9 if m==4 else 8
    boxes=cover(key,depth)
    if boxes is None:
        return None
    result=[]
    for group in components(boxes,depth):
        pos=[(x,y,arb(0)) for x,y in polygon(m)]
        rim=[]
        for i,n in enumerate(sizes):
            choices=iter(sorted({b[i] for b in group}))
            hull=[list(p) for p in panel(n,i,depth,next(choices),m)]
            for k in choices:
                for point,extra in zip(hull,panel(n,i,depth,k,m)):
                    for j in range(3):
                        point[j]=point[j].union(extra[j])
            rim.append(hull)
            pos.extend(hull)
        for i,n in enumerate(caps):
            a,b=rim[i-1][0],rim[i][-1]
            cx,cy=polygon(n)[-1]
            for x,y in polygon(n)[2:-1]:
                v=y/cy
                u=x-v*cx
                pos.append(tuple(o+u*(p-o)+v*(q-o) for o,p,q in zip(pos[i],a,b)))
        result.append({(a,b):sqdist(pos[a],pos[b]) for a,b in combinations(range(len(pos)),2)})
    return result


def consistent(patch, chords, exterior):
    if any(not patch[pair].overlaps(chord(*kind)) for pair,kind in chords):
        return False
    for anchors in exterior:
        for k in range(2,min(len(anchors),4)+1):
            for subset in combinations(anchors,k):
                g=arb_mat(k,k)
                for i,(v,r) in enumerate(subset):
                    g[i,i]=chord(*r)
                    for j,(w,s) in enumerate(subset[:i]):
                        d=patch[min(v,w),max(v,w)]
                        g[i,j]=g[j,i]=(g[i,i]+g[j,j]-d)/2
                det=g.det()
                if det<0 or (k==4 and not det.contains(0)):
                    return False
    return True


def check(faces):
    """Cover all belt folds, including boundary angles; test each component."""
    with ctx.workprec(120):
        known=defaultdict(dict)
        for face in faces:
            n=len(face)
            for i,j in combinations(range(n),2):
                u,v=face[i],face[j]
                known[u][v]=known[v][u]=(n,min(j-i,n+i-j))
        tested=limited=0
        for center,key,labels in patterns(faces):
            cells=distances(key)
            if cells is None:
                limited+=1
                continue
            tested+=1
            local={v:i for i,v in enumerate(labels)}
            chords=[]
            exterior=defaultdict(list)
            for i,v in enumerate(labels):
                for w,kind in known[v].items():
                    if w not in local:
                        exterior[w].append((i,kind))
                    elif i<local[w]:
                        chords.append(((i,local[w]),kind))
            if not any(consistent(d,chords,exterior.values()) for d in cells):
                return dict(excluded=True,reason='folded_polygon_belt_Gram',center=center,
                            side_sizes=key[0],corner_sizes=key[1],components=len(cells))
        return dict(excluded=False,reason='undecided',tested=tested,capped=limited)
