"""Forced-distance, triangle, PSD-minor and spatial-rank necessary tests."""
from .linear_probe import build,np,finite
from .certificates import S,T,chord,fingerprint,distance_bound,ceildiv
from itertools import combinations,permutations
from scipy.linalg import qr
import time

MAX_CLIQUES = None
MAX_SUBSET_VERTICES = None

def add(a,b):return a[0]+b[0],a[1]+b[1]
def sub(a,b):return a[0]-b[1],a[1]-b[0]
def mul(a,b):
    z=[x*y for x in a for y in b];return min(z)//S,ceildiv(max(z),S)
def half(a):return a[0]//2,ceildiv(a[1],2)
def determinant(matrix):
    total=(0,0);n=len(matrix)
    for p in permutations(range(n)):
        term=(S,S)
        for i,j in enumerate(p):term=mul(term,matrix[i][j])
        if sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))%2:total=sub(total,term)
        else:total=add(total,term)
    return total

def key(a,b):return tuple(sorted((a,b)))

def verify(faces,proof):
    D={}
    for f in faces:
        for i,j in combinations(range(len(f)),2):D[key(f[i],f[j])]=chord(len(f),j-i)
    for cert in proof['distances']:
        D[tuple(cert['vertices'])]=distance_bound(faces,cert)
    vertices=proof['vertices'];kind=proof['kind']
    if kind=='negative-distance':return D[tuple(vertices)][1]<0
    a=vertices[0];vs=vertices[1:]
    matrix=[[D[key(a,u)] if u==v else half(sub(add(D[key(a,u)],D[key(a,v)]),D[key(u,v)])) for v in vs] for u in vs]
    result=determinant(matrix)
    return (result[1]<0 if kind=='psd-minor' else result[0]>0 or result[1]<0)

def maximal_cliques(adjacency):
    """Yield every maximal clique of size >=3 without a count or recursion cap."""
    stack=[(set(),set(range(len(adjacency))),set(),None)]
    while stack:
        R,P,X,choices=stack[-1]
        if choices is None:
            if not P and not X:
                stack.pop()
                if len(R)>=3:yield sorted(R)
                continue
            pivot=max(P|X,key=lambda v:len(P&adjacency[v])) if P|X else None
            choices=iter(sorted(P-(adjacency[pivot] if pivot is not None else set())))
            stack[-1]=(R,P,X,choices)
        try:v=next(choices)
        except StopIteration:
            stack.pop();continue
        child=(R|{v},P&adjacency[v],X&adjacency[v],None)
        P.remove(v);X.add(v)
        stack.append(child)


def minor_subsets(vertex_count,pivot,max_subset_vertices=None):
    """All relevant PSD/rank minors; explicit legacy size caps are optional."""
    for size in (2,3,4):
        if vertex_count<size:continue
        yield tuple(sorted(pivot[:size]))
        if max_subset_vertices is None or vertex_count<=max_subset_vertices:
            yield from combinations(range(vertex_count),size)


def check(faces,exhaustive=False,max_cliques=MAX_CLIQUES,max_subset_vertices=MAX_SUBSET_VERTICES):
    for name,value in (('max_cliques',max_cliques),('max_subset_vertices',max_subset_vertices)):
        if value is not None and (type(value) is not int or value<0):
            raise ValueError(name+' must be None or a nonnegative integer')
    started=time.monotonic();A,B,C,b,eq,pairs=build(faces);n=B.shape[0]+1;d=B.shape[1]
    if not d:
        return dict(excluded=False, reason='zero dimension', applicable=False)
    P=np.vstack((np.zeros((1,d)),B));inverse=np.linalg.pinv(C,rcond=1e-10)
    allpairs=list(combinations(range(n),2));delta=np.array([P[u]-P[v] for u,v in allpairs])
    Q=np.array([delta[:,u]*delta[:,v]*(1 if u==v else 2) for u,v in pairs]).T
    coeff=finite(Q@inverse);error=np.max(abs(finite(coeff@C-Q)),axis=1);values=finite(coeff@b)
    forced={pair:(float(value),i) for i,(pair,value,e) in enumerate(zip(allpairs,values,error)) if e<1e-8}
    original={}
    for f in faces:
        for i,j in combinations(range(len(f)),2):
            k=key(f[i],f[j]);original[k]=chord(len(f),j-i);forced[k]=(sum(original[k])/(2*S),None)
    invA=np.linalg.pinv(A,rcond=1e-11);factor=np.eye(n-1)-.5*invA@A
    cache={}
    def cert_for(pair):
        if pair in original:return None
        if pair in cache:return cache[pair]
        value=coeff[forced[pair][1]];lam=[int(round(float(v)*T)) for v in value]
        M=np.zeros((n-1,n-1))
        for c,(fi,i,j) in zip(lam,eq):
            u,v=faces[fi][i]-1,faces[fi][j]-1
            for a,z,sgn in ((u,u,1),(v,v,1),(u,v,-1),(v,u,-1)):
                if a>=0 and z>=0:M[a,z]+=sgn*c/T
        u,v=pair;u-=1;v-=1
        for a,z,sgn in ((u,u,-1),(v,v,-1),(u,v,1),(v,u,1)):
            if a>=0 and z>=0:M[a,z]+=sgn
        Y=finite(invA.T@M@factor)
        cert=dict(input_sha256=fingerprint(faces),vertices=list(pair),Y=[[int(round(float(v)*T)) for v in row] for row in Y]);cert['lambda']=lam
        cache[pair]=cert;return cert
    def propose(vertices,kind):
        certificates=[cert_for(k) for k in combinations(sorted(vertices),2) if k not in original]
        proof=dict(format='forced-distance-minor-1',vertices=list(vertices),kind=kind,distances=certificates)
        if verify(faces,proof):return dict(excluded=True,kind=kind,certificate=proof,seconds=time.monotonic()-started,dimension=d)
    for pair,(value,_) in forced.items():
        if value < -1e-5:
            r=propose(pair,'negative-distance')
            if r:return r
    # Principal Gram minors around each anchor; pivoting proposes large witnesses.
    # A successful proof uses only the handful of forced distances in that witness.
    tested=set();attempts=0
    adjacency=[set() for _ in range(n)]
    for u,v in forced:adjacency[u].add(v);adjacency[v].add(u)
    cliques=[];clique_limit_reached=False
    for a in range(n):
        remaining=set(adjacency[a]);clique=[a]
        while remaining:
            u=max(remaining,key=lambda v:len(remaining&adjacency[v]));clique.append(u);remaining &= adjacency[u]
        if len(clique)>=3:cliques.append(clique)
    if exhaustive:cliques=maximal_cliques(adjacency)
    subset_limit_reached=False
    for clique_index,clique in enumerate(cliques):
        if exhaustive and max_cliques is not None and clique_index>=max_cliques:
            clique_limit_reached=True
            break
        anchor=clique[0];vs=clique[1:]
        G=np.array([[forced[key(anchor,u)][0] if u==v else (forced[key(anchor,u)][0]+forced[key(anchor,v)][0]-forced[key(u,v)][0])/2 for v in vs] for u in vs])
        _,_,pivot=qr(G,pivoting=True)
        if max_subset_vertices is not None and len(vs)>max_subset_vertices:
            subset_limit_reached=True
        for subset in minor_subsets(len(vs),pivot,max_subset_vertices):
            vertices=(anchor,)+tuple(vs[i] for i in subset);k=tuple(sorted(vertices))
            if k in tested:continue
            tested.add(k);attempts+=1
            minor=G[np.ix_(subset,subset)];det=float(np.linalg.det(minor))
            threshold=1e-7*max(1.,float(np.max(abs(minor))))**len(subset)
            if (len(subset)==4 and abs(det)>threshold) or det < -threshold:
                r=propose(vertices,'spatial-rank' if len(subset)==4 else 'psd-minor')
                if r:return r
    return dict(excluded=False,dimension=d,forced_distances=len(forced),minor_tests=attempts,
                resource_limited=clique_limit_reached or subset_limit_reached,
                resource_reasons=(['clique_limit'] if clique_limit_reached else [])+(['subset_vertex_limit'] if subset_limit_reached else []),
                reason='clique_limit' if clique_limit_reached else ('subset_vertex_limit' if subset_limit_reached else 'not_excluded'),
                seconds=time.monotonic()-started)
