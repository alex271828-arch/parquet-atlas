"""Prove a finite reconstruction ordering, never infer one from numerical rank."""
from itertools import combinations
from functools import lru_cache
from exact_model import get_field
from interval_constants import chord,S,ceildiv

def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[1],a[1]-b[0]
def mul(a,b):
    p=[x*y for x in a for y in b];return min(p)//S,ceildiv(max(p),S)
def scale(a,n):return (a[0]*n,a[1]*n) if n>=0 else (a[1]*n,a[0]*n)
def key(a,b):return tuple(sorted((a,b)))

def data(faces):
    F=get_field(tuple(sorted(set(map(len,faces)))));metric={};bounds={}
    for f in faces:
        for i,j in combinations(range(len(f)),2):
            p=key(f[i],f[j]);v=F.chord(len(f),j-i)
            if p in metric:assert metric[p]==v
            metric[p]=v;bounds[p]=chord(len(f),j-i)
    return F,metric,bounds

def guaranteed(v,anchors,F,M,I):
    a,b,c=anchors;r={u:M[key(v,u)] for u in anchors};pairs=list(combinations(anchors,2))
    if r[a]==r[b]==r[c]:return 'equal_radii_distinct_centers'
    if all(p in M for p in pairs):
        x,y,z=[I[p] for p in pairs]
        area=sub(scale(add(add(mul(x,y),mul(x,z)),mul(y,z)),2),add(add(mul(x,x),mul(y,y)),mul(z,z)))
        if area[0]>0:return 'strict_support_triangle'
    for a,b in pairs:
        if key(a,b) not in M:continue
        c=next(u for u in anchors if u not in (a,b))
        A,B,C,L=[I[key(*p)] for p in ((v,a),(v,b),(v,c),(a,b))]
        offset=sub(add(L,A),B)
        if sub(scale(mul(L,sub(A,C)),4),mul(offset,offset))[0]>0:return 'below_altitude'
    for a in anchors:
        b,c=[u for u in anchors if u!=a];ab,ac=key(a,b),key(a,c)
        if ab not in M or ac not in M:continue
        RA,RB,RC,L,K=r[a],r[b],r[c],M[ab],M[ac]
        A=RA+K-RC;B=RA+L-RB
        mismatch=F.mul(F.mul(A,A),L)-F.mul(F.mul(B,B),K)
        if mismatch or (K==L and A==B and B):return 'incompatible_collinear_power'
    return None

def global_relations(placed,basis,F):
    """Express new affine coordinate rows as combinations of placed rows."""
    d=len(basis[0]);pivots={}
    for v in sorted(placed):
        vector=[F.one]+basis[v];weights={v:F.one}
        for p,(row,w) in sorted(pivots.items()):
            c=vector[p]
            if not c:continue
            vector=[x-F.mul(c,y) for x,y in zip(vector,row)]
            for u,value in w.items():weights[u]=weights.get(u,F.zero)-F.mul(c,value)
        p=next((i for i,x in enumerate(vector) if x),None)
        if p is not None:
            inv=F.inv(vector[p]);pivots[p]=([F.mul(x,inv) for x in vector],{u:F.mul(x,inv) for u,x in weights.items() if x})
    out=[]
    for v in range(len(basis)):
        if v in placed:continue
        vector=[F.one]+basis[v];weights={}
        for p,(row,w) in sorted(pivots.items()):
            c=vector[p]
            if not c:continue
            vector=[x-F.mul(c,y) for x,y in zip(vector,row)]
            for u,value in w.items():weights[u]=weights.get(u,F.zero)+F.mul(c,value)
        if not any(vector):out.append((v,{u:x for u,x in weights.items() if x}))
    return out

def analyze(faces,model):
    from flint import fmpq,fmpq_poly
    F,M,I=data(faces);n=model['vertex_count'];basis=[[fmpq_poly([fmpq(x) for x in c]) for c in row] for row in model['basis']]
    adj=[set() for _ in range(n)]
    for a,b in M:adj[a].add(b);adj[b].add(a)
    supports=[[] for _ in range(n)]
    for v in range(n):
        for anchors in combinations(sorted(adj[v]),3):
            rule=guaranteed(v,anchors,F,M,I)
            if rule:supports[v].append((set(anchors),anchors,rule))
    best=None
    for fi,f in sorted(enumerate(faces),key=lambda item:-len(item[1])):
        placed=set(f);order=[]
        while len(placed)<n:
            relations=global_relations(placed,basis,F)
            if relations:
                for v,weights in relations:
                    order.append(dict(kind='affine',vertex=v,weights={str(u):F.serial(x) for u,x in weights.items()}));placed.add(v)
                continue
            selected=None
            for v in range(n):
                if v in placed:continue
                support=next((s for s in supports[v] if s[0]<=placed),None)
                if support:
                    selected=(v,support);break
            if selected is None:break
            v,(_,anchors,rule)=selected;order.append(dict(kind='sphere',vertex=v,anchors=anchors,rule=rule));placed.add(v)
        candidate=dict(finite_order_proved=len(placed)==n,seed_face=fi,order=order,placed_vertices=len(placed),remaining_vertices=n-len(placed),sphere_steps=sum(s['kind']=='sphere' for s in order))
        score=(len(placed),-candidate['sphere_steps'])
        if best is None or score>best[0]:best=(score,candidate)
    result=best[1]
    if result['finite_order_proved']:result['metric_leaf_bound']=2**result['sphere_steps']
    result['scope']='Finite cover modulo Euclidean congruence for injective embeddings; not a realization count.'
    return result
