"""Infer regular planar cycles from two distinct common unit-distance poles."""
from itertools import combinations


def cycles(vertices,neighbors):
    """A deterministic fundamental cycle basis in the common-neighbor graph."""
    parent={}
    for root in sorted(vertices):
        if root in parent:continue
        parent[root]=None
        stack=[root]
        while stack:
            a=stack.pop()
            for b in sorted(neighbors[a]&vertices):
                if b not in parent:
                    parent[b]=a
                    stack.append(b)
    for a in sorted(vertices):
        for b in sorted(neighbors[a]&vertices):
            if a>=b or parent[b]==a or parent[a]==b:continue
            path=[]
            x=a
            while x is not None:
                path.append(x)
                x=parent[x]
            upward=[]
            x=b
            while x not in path:
                upward.append(x)
                x=parent[x]
            ring=path[:path.index(x)+1]+upward[::-1]
            if len(ring)<4:continue
            start=ring.index(min(ring))
            ring=ring[start:]+ring[:start]
            yield min(tuple(ring),tuple(ring[:1]+ring[:0:-1]))


def regular_rims(faces):
    neighbors={}
    for face in faces:
        for i,a in enumerate(face):
            b=face[i-1]
            neighbors.setdefault(a,set()).add(b)
            neighbors.setdefault(b,set()).add(a)
    rings={}
    for a,b in combinations(sorted(neighbors),2):
        common=neighbors[a]&neighbors[b]
        if len(common)<4:continue
        for ring in cycles(common,neighbors):
            rings.setdefault(ring,(a,b))
    return [dict(vertices=list(ring),poles=list(poles)) for ring,poles in sorted(rings.items())]
