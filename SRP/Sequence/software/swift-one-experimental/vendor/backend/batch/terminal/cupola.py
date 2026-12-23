"""Construct explicit capped antiprism witnesses. The belt interface is realized regularly by choice."""
from collections import defaultdict
from pathlib import Path
import sys

ENGINE=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ENGINE))
from trivalent_metric import A,add,sub,scale,norm,chord,sine,cosine,panel,dot,cross


def cycle(face):
    rows=[tuple(face[i:]+face[:i]) for i in range(len(face))]
    rev=face[::-1]
    return min(rows+[tuple(rev[i:]+rev[:i]) for i in range(len(rev))])


def cap_belt(faces):
    byedge={}
    for i,f in enumerate(faces):
        for a,b in zip(f,f[1:]+f[:1]): byedge.setdefault(tuple(sorted((a,b))),[]).append(i)
    for k,p in enumerate(faces):
        n=len(p)
        if n%2 or n<6:continue
        q=[]; prescribed={cycle(p)}
        for a,b in zip(p,p[1:]+p[:1]):
            j,=set(byedge[tuple(sorted((a,b)))])-{k}
            if len(faces[j])!=3:break
            q.append(next(v for v in faces[j] if v not in (a,b)))
        if len(set(q))!=n or set(q)&set(p):continue
        for i in range(n):
            s=(i+1)%n
            prescribed.update([cycle([p[i],p[s],q[i]]),cycle([p[s],q[i],q[s]])])
        for j,t in enumerate(faces):
            if len(t)*2!=n or set(t)&(set(q)|set(p)):continue
            actual=prescribed|{cycle(t)}; linked={v:[] for v in t}
            for a,b in zip(t,t[1:]+t[:1]):
                bfi,=set(byedge[tuple(sorted((a,b)))])-{j}
                square=faces[bfi]
                if len(square)!=4:break
                corners=[v for v in square if v not in (a,b)]
                if len(corners)!=2 or not set(corners)<=set(q):break
                if (q.index(corners[0])-q.index(corners[1]))%n not in (1,n-1):break
                for v in (a,b):
                    ring_neighbor=set((square[square.index(v)-1],square[(square.index(v)+1)%4])).intersection(q)
                    if len(ring_neighbor)!=1:break
                    linked[v].append(ring_neighbor.pop())
                actual.add(cycle(square))
            if any(len(set(l))!=2 or (q.index(l[0])-q.index(l[1]))%n not in (1,n-1) for l in linked.values()):continue
            actual.update(cycle([v,*l]) for v,l in linked.items())
            if actual==set(map(cycle,faces)) and len(actual)==len(faces):
                return p,q,t,linked
    raise ValueError('The input is not a supported capped antiprism belt')


def coordinates(plan,cap_side):
    p,q,t,linked=plan
    n=len(p);pos={v:(x,y,A()) for v,(x,y) in zip(p,panel(n))}
    center=tuple(sum(row[j] for row in pos.values())/n for j in range(3));alpha=cosine(1,n)
    mids=[scale(add(pos[a],pos[b]),A(1)/2) for a,b in zip(p,p[1:]+p[:1])]
    rim=[add(center,scale(sub(mid,center),1/alpha)) for mid in mids]
    belt_height=(1-norm(sub(pos[p[0]],rim[0]))).sqrt()
    cap_radius=1/(2*sine(1,len(t))); rim_apothem=alpha/(2*sine(1,n))
    for v,(a,b) in linked.items():
        mid=scale(add(rim[q.index(a)],rim[q.index(b)]),A(1)/2)
        top=add(center,scale(sub(mid,center),cap_radius/rim_apothem))
        h=(1-norm(sub(top,rim[q.index(a)]))).sqrt()
        pos[v]=add(top,(A(),A(),belt_height+cap_side*h))
    pos.update({v:add(r,(A(),A(),belt_height)) for v,r in zip(q,rim)})
    return pos


def empty_parallel_bounds(faces,points,orientation):
    # Any common visibility center must satisfy one global orientation of the
    # closed face halfspaces. Sum them with positive coefficients to eliminate
    # x,y exactly; no symmetry assumption about the center is necessary.
    groups=defaultdict(list)
    for i,f in enumerate(faces):
        n=scale(cross(sub(points[f[1]],points[f[0]]),sub(points[f[2]],points[f[0]])),orientation)
        b=dot(n,points[f[0]])
        # Equal vertical normal components collect cyclic orbits. Only an
        # exact zero horizontal sum is actually used in the implication.
        groups[n[2].text()].append((i,n,b))
    lower,upper=[],[]
    for rows in groups.values():
        n=tuple(sum(row[1][a] for row in rows) for a in range(3))
        if n[0].sign() or n[1].sign() or not n[2]:continue
        bound=sum(row[2] for row in rows)/n[2]
        (lower if n[2].sign()<0 else upper).append((bound,[row[0] for row in rows]))
    for a,l in lower:
        for b,u in upper:
            if (a-b).sign()>0:
                return dict(lower_faces=l,upper_faces=u,necessary_z_lower=a.text(),necessary_z_upper=b.text())
    return None
