"""Exact panel placements from a trivalent fold word, in the oriented input gauge."""
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent/'software/srp-realizations-v0.1'))
from algebraic import A, add, sub, scale, cross, dot, norm, cosine, sine, chord


class Excluded(Exception):
    """Contradictory exact equalities or inequalities for this word."""


class Unresolved(Exception):
    """The proposed construction did not fix its next object."""


@lru_cache(None)
def panel(n):
    """Vertices of the unit regular n-gon starting at (0,0), (1,0), turning left."""
    x, y = A(), A()
    points = []
    for k in range(n):
        points.append((x,y))
        x = x + cosine(2*k,n)
        y = y + sine(2*k,n)
    return points


@lru_cache(None)
def transverse(m,n,k):
    """Dot and unsigned normal component of the adjoining face's transverse unit ray."""
    cm,cn,ck = (-cosine(2,t) for t in (m,n,k))
    denominator = sine(2,m)*sine(2,n)
    if denominator.sign()<=0:
        raise Unresolved('Face angle is not strictly between zero and pi')
    d = (ck-cm*cn)/denominator
    h2 = 1-d*d
    if h2.sign()<0:
        raise Excluded(f'Incompatible trivalent corner {(m,n,k)}: negative squared height')
    return d,h2.sqrt()


def affine_point(origin, u, x, v, y):
    return add(origin,add(scale(u,x),scale(v,y)))


def hinged_face(faces,points,step,sign):
    parent, child = faces[step['parent']],faces[step['child']]
    a,b = step['edge']
    if parent[(parent.index(a)+1)%len(parent)]!=b:
        a,b=b,a
    if (parent[(parent.index(a)+1)%len(parent)]!=b or
            child[(child.index(b)+1)%len(child)]!=a):
        raise Unresolved('Hinge does not have opposite oriented edge uses')
    v=step['vertex']
    incident=[i for i,f in enumerate(faces) if v in f]
    if v not in (a,b) or len(incident)!=3 or not {step['parent'],step['child']}<=set(incident):
        raise Unresolved('Hinge has no trivalent endpoint')
    other, = set(incident) - {step['parent'],step['child']}
    m,n=len(parent),len(child)
    e=sub(points[b],points[a])
    back=sub(points[parent[parent.index(a)-1]],points[a])
    # Inward transverse of parent, perpendicular to the unit edge a -> b.
    q=scale(sub(back,scale(e,-cosine(2,m))),1/sine(2,m))
    normal=cross(e,q)
    d,h=transverse(m,n,len(faces[other]))
    if sign not in (-1,1):
        raise Unresolved('Illegal orientation sign')
    q_child=add(scale(q,d),scale(normal,h*sign))
    i=child.index(b)
    return {v:affine_point(points[b],scale(e,-1),x,q_child,y)
            for v,(x,y) in zip(child[i:]+child[:i],panel(n))}


def anchored_face(face,anchors,points):
    local=dict(zip(face,panel(len(face))))
    a,b,c=anchors
    if len({a,b,c})!=3 or any(v not in local or v not in points for v in anchors):
        raise Unresolved('Panel needs three fixed distinct corners')
    for i,j in combinations(anchors,2):
        if norm(sub(points[i],points[j]))!=chord(len(face),face.index(i)-face.index(j)):
            raise Excluded(f'Incompatible fixed panel corners {i}, {j}')
    ax,ay=local[a]
    bx,by=local[b][0]-ax,local[b][1]-ay
    cx,cy=local[c][0]-ax,local[c][1]-ay
    den=bx*cy-by*cx
    if not den:raise Unresolved('Degenerate panel anchors')
    u=sub(points[b],points[a]);v=sub(points[c],points[a])
    placed={}
    for label,(x,y) in local.items():
        x,y=x-ax,y-ay
        placed[label]=affine_point(points[a],u,(x*cy-y*cx)/den,v,(bx*y-by*x)/den)
    return placed


def sphere_vertex(faces,points,step,sign):
    v=step['vertex']
    anchors=step['anchors']
    if v in points or len(set(anchors))!=len(anchors) or any(a not in points for a in anchors):
        raise Unresolved('Invalid sphere anchors')
    radius={}
    for face in faces:
        if v not in face:continue
        for a in set(anchors).intersection(face):
            q=chord(len(face),face.index(a)-face.index(v))
            if a in radius and radius[a]!=q:
                raise Excluded(f'Inconsistent prescribed radii at {a}, {v}')
            radius[a]=q
    if any(a not in radius for a in anchors):
        raise Unresolved('Missing prescribed sphere radius')
    if sign not in (-1,1):raise Unresolved('Illegal sphere sign')
    for a,b,c in combinations(anchors,3):
        u=sub(points[b],points[a]);w=sub(points[c],points[a]);normal=cross(u,w)
        den=norm(normal)
        if not den:continue
        uu,uw,ww=norm(u),dot(u,w),norm(w)
        ub=(radius[a]-radius[b]+uu)/2
        wc=(radius[a]-radius[c]+ww)/2
        offset=add(scale(u,(ww*ub-uw*wc)/den),scale(w,(uu*wc-uw*ub)/den))
        height2=(radius[a]-norm(offset))/den
        if height2.sign()<0:
            raise Excluded(f'Empty intersection of the prescribed spheres for {v}')
        xyz=add(add(points[a],offset),scale(normal,height2.sqrt()*sign))
        if any(norm(sub(xyz,points[k]))!=radius[k] for k in anchors):
            raise Excluded(f'Additional prescribed sphere excludes vertex {v}')
        return {v:xyz}
    raise Unresolved(f'No noncollinear triple of sphere centers for vertex {v}')


def metric_pose(faces,plan,signs):
    """Return ('metric', qqbar points), ('excluded', reason), or ('open', reason)."""
    root=faces[plan['base_face']]
    points={label:(x,y,A()) for label,(x,y) in zip(root,panel(len(root)))}
    try:
        if 'seed' in plan:
            from docked_rims import place
            points.update(place(faces,plan['seed'],points))
        for step in plan['steps']:
            if step['kind']=='hinge':
                placed=hinged_face(faces,points,step,signs[step['component']])
            elif step['kind']=='panel':
                placed=anchored_face(faces[step['child']],step['anchors'],points)
            elif step['kind']=='sphere':
                placed=sphere_vertex(faces,points,step,signs[step['sign_index']])
            else:
                raise Unresolved('Unsupported construction step')
            for vertex,xyz in placed.items():
                if vertex in points and points[vertex]!=xyz:
                    raise Excluded(f'Different exact placements at vertex {vertex}')
                points[vertex]=xyz
        if set(points)!=set().union(*faces):
            raise Unresolved('The schedule does not place the whole body')
        # All pair distances determine the labeled regular polygon up to isometry,
        # including planarity. Test even faces whose coordinates were fixed indirectly.
        for fi,face in enumerate(faces):
            for (i,a),(j,b) in combinations(enumerate(face),2):
                if norm(sub(points[a],points[b]))!=chord(len(face),j-i):
                    raise Excluded(f'Incorrect prescribed chord in face {fi}, vertices {a} and {b}')
    except Excluded as error:
        return 'excluded',str(error)
    except (Unresolved,ArithmeticError) as error:
        return 'open',str(error)
    return 'metric',points
