"""A finite distance construction and exact homogeneous separation tests."""
from itertools import combinations
import json
from math import prod
import numpy as np
from scipy.optimize import linprog
import z3 as z

S=z.simplify
Q=z.RealVal


def exact_sum(terms):return S(sum(terms,Q(0)))
def dot(a,b):return exact_sum(x*y for x,y in zip(a,b))
def sub(a,b):return [S(x-y) for x,y in zip(a,b)]
def cross(a,b):return [S(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3]) for i in range(3)]
def decide(predicate):
    value=S(predicate)
    if z.is_true(value):return True
    if z.is_false(value):return False
    raise ArithmeticError('A scalar sign did not reduce to an exact Boolean')


def positive(x):return decide(x>0)
def zero(x):return decide(x==0)
def number(x):
    x=S(x)
    return float((x.approx(15) if z.is_algebraic_value(x) else x).as_fraction())
def key(a,b):return tuple(sorted((a,b)))


def construction(faces,turn):
    lengths={}
    turns={}
    for n in sorted({len(f) for f in faces}):
        equations=[]
        u=turn(n,equations)
        if equations:
            solver=z.Tactic('qfnra-nlsat').solver()
            solver.add(*equations)
            if solver.check()!=z.sat:return None
            u=solver.model().eval(u)
        turns[n]=u
        seq=[Q(2),u]
        for k in range(2,n//2+1):seq.append(S(u*seq[-1]-seq[-2]))
        for f in faces:
            if len(f)!=n:continue
            for i,j in combinations(range(n),2):
                dist=S((2-seq[min(j-i,n-j+i)])/(2-u))
                pair=key(f[i],f[j])
                if pair in lengths and not zero(lengths[pair]-dist):
                    return dict(impossible='conflicting face chords',pair=pair)
                lengths[pair]=dist
    anchor=max(faces,key=len)
    u=turns[len(anchor)]
    h=S(z.Sqrt(1-u*u/4))
    P={anchor[0]:[Q(0)]*3,anchor[1]:[Q(1),Q(0),Q(0)],anchor[2]:[S(1+u/2),h,Q(0)]}
    for j in range(3,len(anchor)):
        a,b,c=anchor[j-3:j]
        P[anchor[j]]=[S(x+(1+u)*(y-w)) for x,y,w in zip(P[a],P[c],P[b])]
    known=set(P)
    missing=set(v for f in faces for v in f)-known
    plan=[]
    while missing:
        chosen=None
        for v in sorted(missing):
            neighbors=sorted(w for w in known if key(v,w) in lengths)
            for a,b,c in combinations(neighbors,3):
                if not all(key(i,j) in lengths for i,j in combinations((a,b,c),2)):continue
                uv=lambda i,j:lengths[key(i,j)]
                uu,vv=uv(a,b),uv(a,c)
                d=S((uu+vv-uv(b,c))/2)
                det=S(uu*vv-d*d)
                if not positive(det):continue
                e=S((uv(v,a)+uu-uv(v,b))/2)
                f=S((uv(v,a)+vv-uv(v,c))/2)
                l=S((vv*e-d*f)/det)
                m=S((uu*f-d*e)/det)
                height2=S((uv(v,a)-l*e-m*f)/det)
                if positive(-height2):return dict(impossible='negative squared lift',labels=[v,a,b,c],value=height2.sexpr())
                chosen=(v,a,b,c,l,m,S(z.Sqrt(height2)))
                break
            if chosen:break
        if not chosen:return None
        v=chosen[0]
        plan.append(chosen)
        known.add(v)
        missing.remove(v)
    return P,plan,lengths


def solve_linear(matrix,rhs):
    a=[list(row)+[v] for row,v in zip(matrix,rhs)]
    n=len(a)
    for j in range(n):
        pivot=next((i for i in range(j,n) if not zero(a[i][j])),None)
        if pivot is None:return None
        a[j],a[pivot]=a[pivot],a[j]
        q=a[j][j]
        a[j]=[S(x/q) for x in a[j]]
        for i in range(n):
            if i!=j and not zero(a[i][j]):
                q=a[i][j]
                a[i]=[S(x-q*y) for x,y in zip(a[i],a[j])]
    return [r[-1] for r in a]


def separate(rows):
    """Gordan alternative. Every accepted primal or dual is checked exactly."""
    A=np.array([[number(v) for v in row] for row in rows])
    n,d=A.shape
    primal=linprog(np.zeros(d),A_ub=-A,b_ub=-np.ones(n),bounds=(None,None),method='highs')
    if primal.success:
        x=[Q(float(v).as_integer_ratio()[0])/float(v).as_integer_ratio()[1] for v in primal.x]
        x=list(map(S,x))
        if all(positive(dot(r,x)) for r in rows):return True,[v.sexpr() for v in x]
    dual=linprog(np.zeros(n),A_eq=np.vstack([A.T,np.ones(n)]),b_eq=[0]*d+[1],method='highs')

    def dependence(indices):
        cols=[[*rows[i],Q(1)] for i in indices]
        # The target is (0,...,0,1) and each column ends in 1.
        w=solve_linear([[dot(a,b) for b in cols] for a in cols],[Q(1)]*len(cols))
        if w is None or any(positive(-v) for v in w):return None
        if any(not zero(dot(w,col)-(1 if j==d else 0)) for j,col in enumerate(zip(*cols))):return None
        return [list(map(int,indices)),[v.sexpr() for v in w]]
    if dual.success:
        support=list(np.flatnonzero(dual.x>1e-9))
        if 1<=len(support)<=d+1:
            proof=dependence(support)
            if proof:return False,proof
    # Finite exact fallback. A feasible closed system A*x>=1 has a unique
    # minimum-norm point, in the span of <=d independent active rows.
    for k in range(1,min(d,n)+1):
        for indices in combinations(range(n),k):
            U=[rows[i] for i in indices]
            w=solve_linear([[dot(a,b) for b in U] for a in U],[Q(1)]*k)
            if w is None:continue
            x=[dot(w,col) for col in zip(*U)]
            if all(positive(dot(r,x)) for r in rows):return True,[v.sexpr() for v in x]
    for k in range(1,min(d+1,n)+1):
        for indices in combinations(range(n),k):
            proof=dependence(indices)
            if proof:return False,proof
    raise ArithmeticError('No exact alternative found')


def geometry(P,faces):
    star=[]
    for f in faces:
        a,b,c=[P[i] for i in f[:3]]
        n=cross(sub(b,a),sub(c,a))
        star.append([*[-v for v in n],dot(n,a)])
    yield 'strict_star',[*star,[Q(0),Q(0),Q(0),Q(1)]]
    for i in P:
        yield f'expose_{i}',[sub(P[i],p) for j,p in P.items() if j!=i]
    for (i,f),(j,g) in combinations(enumerate(faces),2):
        shared=sorted(set(f)&set(g))
        def side(v):
            if not shared:return [*P[v],Q(1)]
            ray=sub(P[v],P[shared[0]])
            return cross(ray,sub(P[shared[1]],P[shared[0]])) if len(shared)==2 else ray
        illegal=len(shared)>2 or (len(shared)==2 and any(
            (face.index(shared[0])-face.index(shared[1]))%len(face) not in (1,len(face)-1) for face in (f,g)))
        if illegal:
            yield f'illegal_contact_{i}_{j}',[[Q(0)]]
        else:
            yield f'separate_{i}_{j}',[side(v) for v in f if v not in shared]+[
                [-x for x in side(v)] for v in g if v not in shared]


def run_bank(faces,out,enumerate_all,turn,limit=4096,deadline=None):
    from time import monotonic
    build=construction(faces,turn)
    if build is None:return None
    if isinstance(build,dict):
        return dict(result='absence',global_search_complete=True,existence_decided=True,poses=[],obstruction=build)
    anchor,plan,lengths=build
    size=prod(1 if zero(op[-1]) else 2 for op in plan)
    if size>limit:return None
    ends=[]
    poses=[]
    for word in range(size):
        if deadline is not None and monotonic()>=deadline:break
        bits=word
        P=anchor.copy()
        for v,a,b,c,l,m,h in plan:
            U,V=sub(P[b],P[a]),sub(P[c],P[a])
            if not zero(h):
                if bits&1:h=-h
                bits>>=1
            P[v]=[S(x+l*u+m*w+h*n) for x,u,w,n in zip(P[a],U,V,cross(U,V))]
        miss=next(((a,b) for (a,b),q in lengths.items() if not zero(dot(sub(P[a],P[b]),sub(P[a],P[b]))-q)),None)
        if miss:
            ends.append(dict(word=word,failed_chord=miss))
            continue
        witnesses={}
        for name,rows in geometry(P,faces):
            verdict,certificate=separate(rows)
            if not verdict:
                ends.append(dict(word=word,failed=name,dependence=certificate))
                break
            witnesses[name]=certificate
        else:
            poses.append({str(v):[x.sexpr() for x in p] for v,p in P.items()})
            ends.append(dict(word=word,pose=len(poses)))
            (out/f'pose-{len(poses)}.json').write_text(json.dumps(witnesses,indent=2)+'\n')
            if not enumerate_all:break
    complete=len(ends)==size
    result=('enumeration_complete' if complete and enumerate_all else 'exists') if poses else ('absence' if complete else 'unresolved')
    if poses and enumerate_all and not complete:result='unresolved'
    return dict(result=result,global_search_complete=complete,existence_decided=bool(poses) or complete,poses=poses,
                finite_starts=size,classified_starts=len(ends),construction=[[*op[:4],*[x.sexpr() for x in op[4:]]] for op in plan],endpoints=ends)
