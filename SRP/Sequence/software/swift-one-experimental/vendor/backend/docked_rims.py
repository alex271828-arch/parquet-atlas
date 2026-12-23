"""Closed placements of two congruent regular faces determined by squares or a triangle belt."""
from collections import defaultdict
from itertools import combinations



def seeds(faces):
    """Return a necessary marked pair once. Other faces may impose further constraints."""
    def edge(a,b):return (a,b) if a<b else (b,a)
    owners=defaultdict(list)
    by_vertices={frozenset(f):i for i,f in enumerate(faces)}
    for i,f in enumerate(faces):
        for a,b in zip(f,f[1:]+f[:1]):
            owners[edge(a,b)].append(i)
    def across(i,a,b):
        neighboring=owners[edge(a,b)]
        return next((j for j in neighboring if j!=i),None) if len(neighboring)==2 else None

    triangles={frozenset(f):i for i,f in enumerate(faces) if len(f)==3}
    bridges_by_pair=defaultdict(list)
    for si,f in enumerate(faces):
        if len(f)==4:
            around=[across(si,a,b) for a,b in zip(f,f[1:]+f[:1])]
            for opposite in (around[::2],around[1::2]):
                if None not in opposite and opposite[0]!=opposite[1]:
                    bridges_by_pair[tuple(sorted(opposite))].append((si,f))
        if len(f)>=5:
            next_vertices=[]
            for a,b in zip(f,f[1:]+f[:1]):
                j=across(si,a,b)
                if j is None or len(faces[j])!=3:break
                next_vertices.append(next(v for v in faces[j] if v not in (a,b)))
            if len(set(next_vertices))==len(f):
                j=by_vertices.get(frozenset(next_vertices))
                if j is not None and j!=si:
                    bridges_by_pair.setdefault(tuple(sorted((si,j))),[])
    for (i,j),squares in sorted(bridges_by_pair.items()):
        p,q=faces[i],faces[j]; n=len(p)
        if len(q)!=n or set(p)&set(q):continue
        P=set(p);Q=set(q)
        bridges=[]
        for si,f in squares:
            if not set(f)<=P|Q:continue
            for k in range(4):
                a,b,c,d=f[k:]+f[:k]
                if a in P and b in P and c in Q and d in Q:
                    if b==p[(p.index(a)+1)%n]:
                        bridges.append((p.index(a),d,c,si))
                    elif a==p[(p.index(b)+1)%n]:
                        bridges.append((p.index(b),c,d,si))
                    break
        for direction in (-1,1):
            for shift in range(n):
                correspondence=[q[(direction*t+shift)%n] for t in range(n)]
                matched=[(t,si) for t,left,right,si in bridges
                         if correspondence[t]==left and correspondence[(t+1)%n]==right]
                pair=next(((si,sj) for (t,si),(u,sj) in combinations(matched,2)
                           if (2*(t-u))%n),None)
                if pair:
                    yield dict(base_face=i,other_face=j,kind='square translation',
                               correspondence=correspondence,square_witnesses=list(pair))
                    continue
                if n<5:continue
                belt=[]
                for t in range(n):
                    s=(t+1)%n
                    belt.extend([frozenset((p[t],p[s],correspondence[t])),
                                 frozenset((correspondence[t],correspondence[s],p[s]))])
                if all(f in triangles for f in belt):
                    yield dict(base_face=i,other_face=j,kind='alternating triangles',
                               correspondence=correspondence,triangle_witnesses=[triangles[f] for f in belt])


def place(faces,seed,points):
    """Return the upper-face vertices on one side of the base, up to ambient reflection."""
    from trivalent_metric import A, add, sub, scale, norm, cross, cosine, sine
    p=faces[seed['base_face']]
    n=len(p)
    upper=seed['correspondence']
    e=sub(points[p[1]],points[p[0]])
    w=sub(points[p[2]],points[p[1]])
    normal=scale(cross(e,w),1/sine(2,n))
    if seed['kind']=='square translation':
        # Two matched nonparallel rim edge vectors determine the upper regular
        # polygon up to translation t. Both square crossbars then equal t and
        # are perpendicular to those two vectors; |t|=1.
        return {upper[t]:add(points[v],normal) for t,v in enumerate(p)}
    if seed['kind']!='alternating triangles' or n<5:
        raise ValueError('Unsupported regular rim seed')
    # Each top vertex is equidistant from consecutive lower vertices. Its
    # tangential projection is a trigonometric polynomial of degree two in
    # the edge phase vanishing at n>=5 phases, hence identically zero. Its
    # constant/first/second harmonics force horizontal projection t=0,M=kI.
    # The 3D upper rim basis is orthogonal and equal in norm: its two vertical
    # components have product zero and equal squares, so both vanish. k=±R.
    center=tuple(sum((points[v][j] for v in p),A())/n for j in range(3))
    alpha=cosine(1,n)
    mids=[scale(add(points[a],points[b]),A(1)/2) for a,b in zip(p,p[1:]+p[:1])]
    radial=[scale(sub(m,center),1/alpha) for m in mids]
    # In the opposite phase even the planar part of a unit crossbar is too
    # long. Check the signs exactly rather than selecting the regular picture.
    negative=A(1)-norm(sub(points[p[0]],sub(center,radial[0])))
    positive=A(1)-norm(sub(points[p[0]],add(center,radial[0])))
    if negative.sign()>=0 or positive.sign()<=0:
        raise ArithmeticError('Both antiprism phase inequalities were not certified')
    shift=add(center,scale(normal,positive.sqrt()))
    return {v:add(shift,radial[t]) for t,v in enumerate(upper)}
