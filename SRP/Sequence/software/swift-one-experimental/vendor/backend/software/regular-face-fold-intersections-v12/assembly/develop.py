"""Exact development when all edge dihedrals are determined in one mirror convention."""
from functools import lru_cache
from time import monotonic
from exact import algebraic_value, z
from universal_exact.geometry import zero
from universal_exact.model import turn


@lru_cache(maxsize=64)
def turn_angle(n):
    equations=[]
    c=turn(n,equations)
    if equations:
        solver=z.Tactic('qfnra-nlsat').solver()
        solver.add(*equations)
        if solver.check()!=z.sat:raise ArithmeticError('Regular face angle isolation failed')
        c=solver.model().eval(c)
    c=z.simplify(c/2)
    return c,z.simplify(z.Sqrt(1-c*c))


def develop(faces,pins,orientation,deadline=None):
    turn_cache={n:turn_angle(n) for n in set(map(len,faces))}
    values={}
    def angle(value):
        if value not in values:
            t=algebraic_value(value)
            den=z.simplify(1+t*t)
            values[value]=(z.simplify((1-t*t)/den),z.simplify(orientation*2*t/den))
        return values[value]
    folds={tuple(sorted((a,b))):angle(t) for a,b,t in pins}
    return walk(faces,folds,turn_cache,z.RealVal(0),z.RealVal(1),z.simplify,
                lambda a,b:zero(a-b),deadline)


def walk(faces,folds,turn_cache,nil,one,clean,equals,deadline):
    def equal_vec(x,y):return all(equals(a,b) for a,b in zip(x,y))
    def plus(x,y):return [clean(a+b) for a,b in zip(x,y)]
    def minus(x,y):return [clean(a-b) for a,b in zip(x,y)]
    def rotate(axis,x,c,s):
        y=[clean(axis[(i+1)%3]*x[(i+2)%3]-axis[(i+2)%3]*x[(i+1)%3]) for i in range(3)]
        return [clean(c*a+s*b) for a,b in zip(x,y)]
    directed={(a,f[(i+1)%len(f)]):j for j,f in enumerate(faces) for i,a in enumerate(f)}
    anchor=max(range(len(faces)),key=lambda i:len(faces[i]))
    a,b=faces[anchor][:2]
    points={a:[nil,nil,nil],b:[one,nil,nil]}
    normals={anchor:[nil,nil,one]}
    todo=[(anchor,a,b)]
    while todo:
        if deadline and monotonic()>deadline:raise TimeoutError
        j,a,b=todo.pop()
        face=faces[j];n=normals[j]
        cs,sn=turn_cache[len(face)]
        i=face.index(a)
        direction=minus(points[b],points[a]);current=points[b]
        for step in range(2,len(face)+2):
            direction=rotate(n,direction,cs,sn)
            current=plus(current,direction)
            v=face[(i+step)%len(face)]
            if v in points:
                if not equal_vec(points[v],current):
                    return None,dict(reason='inconsistent_vertex_development',face=j,vertex=v)
            else:points[v]=current
        for i,a in enumerate(face):
            b=face[(i+1)%len(face)];k=directed[b,a]
            c,s=folds[tuple(sorted((a,b)))]
            other=rotate(minus(points[b],points[a]),n,c,-s)
            if k in normals:
                if not equal_vec(normals[k],other):
                    return None,dict(reason='inconsistent_dual_holonomy',face=j,other=k,edge=[a,b])
            else:
                normals[k]=other
                todo.append((k,b,a))
    return points,dict(faces_developed=len(normals),unit_hinges_checked=len(folds))
