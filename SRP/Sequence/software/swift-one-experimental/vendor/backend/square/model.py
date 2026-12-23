"""Recognize two alternating contacts hinged on one regular pentagon and closed by a square."""
from itertools import product


def orientations(face):
    for order in (face,face[::-1]):
        for start in range(len(face)):
            yield tuple(order[start:]+order[:start])


def recognize(faces):
    tris={frozenset(f) for f in faces if len(f)==3}
    panels=[f for f in faces if len(f)==5]
    squares=[f for f in faces if len(f)==4]
    vs=set().union(*map(set,faces))
    def tri(a,b,c):return frozenset((a,b,c)) in tris
    def contact(o,j,u,base):
        inc=[f for f in faces if j in f]
        if sorted(map(len,inc))!=[3,3,5,5]:return []
        out=[]
        for p in inc:
            if len(p)!=5 or set(p)&set(base)!={j}:continue
            for v,x,a,b,y in orientations(p):
                if v==j and tri(j,u,x) and tri(j,o,y):out.append([x,a,b,y])
        return out
    for f in panels:
        for base in orientations(f):
            o,j,u,v,k=base
            for left,right in product(contact(o,j,u,base),contact(o,k,v,base)):
                lx,la,lb,ly=left; rx,ra,rb,ry=right
                for sq in squares:
                    for h,l,s,r in orientations(sq):
                        if not (tri(o,ly,h) and tri(o,ry,h) and tri(ly,lb,l) and tri(ly,h,l) and tri(ry,rb,r) and tri(ry,h,r)):
                            continue
                        for ll in vs:
                            if not(tri(l,lb,ll) and tri(l,s,ll)):continue
                            for rr in vs:
                                if not(tri(r,rb,rr) and tri(r,s,rr)):continue
                                for cap in vs:
                                    if not(tri(s,ll,cap) and tri(s,rr,cap)):continue
                                    for end in vs:
                                        if not(tri(rr,rb,end) and tri(rr,cap,end) and tri(rb,ra,end)):continue
                                        role=dict(o=o,j=j,u=u,v=v,k=k,lx=lx,la=la,lb=lb,ly=ly,rx=rx,ra=ra,rb=rb,ry=ry,h=h,l=l,s=s,r=r,ll=ll,rr=rr,cap=cap,end=end)
                                        if len(set(role.values()))!=len(role):continue
                                        for extra in extensions(faces,role,tris):
                                            yield extra

def extensions(faces,role,tris):
    q=role;vs=set().union(*map(set,faces))-set(q.values())
    def tri(a,b,c):return frozenset((a,b,c)) in tris
    expanded=[]
    for pole in sorted(vs):
        if not(tri(pole,q['end'],q['cap']) and tri(pole,q['end'],q['ra'])):continue
        for panel in faces:
            if len(panel)!=5:continue
            for p,cap,ll,a17,a10 in orientations(panel):
                if (p,cap,ll)!=(pole,q['cap'],q['ll']) or a17 not in vs or a10 not in vs:continue
                expanded.append(dict(role,pole=pole,a17=a17,a10=a10))
    yield from expanded or [role]
