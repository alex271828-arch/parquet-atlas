"""Regular-face chord equalities in the flanking-ray variables of the star network."""
from collections import Counter, defaultdict
from functools import lru_cache
from . import affine_field as K


def edge(a,b):
    return (a,b) if a<b else (b,a)


@lru_cache(maxsize=9)
def polygon(n):
    """Coordinates of every corner in the generally oblique unit basis p1,p[-1]."""
    t=K.twice_cos(n)
    xs=[(K.ZERO,K.ZERO),(K.ONE,K.ZERO)]
    old=(K.ONE,K.ZERO)
    step=(t,K.ONE)
    for _ in range(2,n):
        xs.append(tuple(K.add(a,b) for a,b in zip(xs[-1],step)))
        old,step=step,tuple(K.sub(K.mul(t,a),b) for a,b in zip(step,old))
    return tuple(xs)


@lru_cache(maxsize=128)
def chord(n,i):
    a,b=polygon(n)[min(i%n,(-i)%n)]
    return K.sub(K.add(K.mul(a,a),K.mul(b,b)),K.mul(K.twice_cos(n),K.mul(a,b)))


@lru_cache(maxsize=8192)
def crossing(n,i,m,j):
    a,b=polygon(n)[i]
    c,d=polygon(m)[j]
    base=K.sub(K.add(chord(n,i),chord(m,j)),K.mul(K.TWO,K.mul(a,c)))
    base=K.add(base,K.mul(K.twice_cos(m),K.mul(a,d)))
    base=K.add(base,K.mul(K.twice_cos(n),K.mul(b,c)))
    return base,K.neg(K.mul(K.TWO,K.mul(b,d)))


def pair_expressions(faces):
    oriented={(f[i-1],v):(f,i) for f in faces for i,v in enumerate(f)}
    expressions=defaultdict(set)
    for f in faces:
        for i,v in enumerate(f):
            for j in range(i):
                expressions[edge(v,f[j])].add((chord(len(f),i-j),K.ZERO,None))
    for (a,b),(f,i) in oriented.items():
        if a>=b:
            continue
        g,k=oriented[b,a]
        for x in range(2,len(f)):
            v=f[(i-1+x)%len(f)]
            for y in range(2,len(g)):
                w=g[(k-y)%len(g)]
                A,B=crossing(len(f),x,len(g),y)
                expressions[edge(v,w)].add((A,B,(a,b)))
    return expressions


def internal_columns(faces,edge_vars):
    """Number the flanking-product classes in a fixed sparse-elimination order."""
    parent={}
    def root(a):
        parent.setdefault(a,a)
        while parent[a]!=a:
            parent[a]=parent[parent[a]]
            a=parent[a]
        return a
    links=defaultdict(dict)
    for f in faces:
        for i,v in enumerate(f):
            links[v][f[i-1]]=f[(i+1)%len(f)]
    for v,rays in links.items():
        if len(rays)==4:
            for a,b in rays.items():
                parent[root(edge(v,a))]=root(edge(v,rays[b]))
    representatives={k:root(k) for k in edge_vars}
    index={k:i for i,k in enumerate(sorted(set(representatives.values())))}
    columns={e:index[k] for e,k in representatives.items()}
    translated={col:edge_vars[e] for e,col in columns.items()}
    if any(translated[col]!=edge_vars[e] for e,col in columns.items()):
        raise ValueError("inconsistent four-star edge variables")
    return columns,translated


def combine(terms):
    result={}
    for scalar,form in terms:
        for i,q in form:
            result[i]=K.add(result.get(i,K.ZERO),K.mul(scalar,q))
    return tuple(sorted((i,q) for i,q in result.items() if q!=K.ZERO))


@lru_cache(maxsize=1)
def _sparse_transport(faces, column_items):
    """Keep one map's exact sparse forms across the quick and final grids."""
    columns = dict(column_items)
    variables=sorted({v for f in faces for v in f})
    known={(v,v):() for v in variables}
    equations=set()

    def record(pair,form):
        old=known.get(pair)
        if old is None:
            if len(form)<=4:
                known[pair]=form
        elif old!=form:
            diff=combine(((K.ONE,old),(K.integer(-1),form)))
            if diff and sum(i>=0 for i,_ in diff)<=3:
                equations.add(diff)
            if (len(form),form)<(len(old),old):
                known[pair]=form

    for pair,forms in pair_expressions(faces).items():
        for a,b,e in sorted(forms,key=repr):
            terms=[(-1,a)] if a!=K.ZERO else []
            if b!=K.ZERO:
                terms.append((columns[e],b))
            record(pair,tuple(terms))
    for _ in range(2):
        for f in faces:
            if len(f)<4:
                continue
            s=K.add(K.ONE,K.twice_cos(len(f)))
            for j in range(len(f)):
                four=[f[(j+k)%len(f)] for k in range(4)]
                for v in variables:
                    keys=[edge(v,w) for w in four]
                    a,b,c,d=[known.get(key) for key in keys]
                    if a is not None and b is not None and c is not None:
                        record(keys[3],combine(((K.ONE,a),(K.neg(s),b),(s,c))))
                    elif a is None and b is not None and c is not None and d is not None:
                        record(keys[0],combine(((K.ONE,d),(K.neg(s),c),(s,b))))
    return known, frozenset(equations)


def transport(faces, columns, eliminate):
    # Cache only the common derivation. The elimination step never mutates
    # either the sparse equations or the known squared-distance forms.
    known, equations = _sparse_transport(tuple(map(tuple, faces)), tuple(sorted(columns.items())))
    if not eliminate:
        return equations
    from .affine_reduce import additional
    return equations | additional(faces, known, equations, 1+max(columns.values()))


def equations(faces,edge_vars,*,eliminate=False):
    """Return (low constant, high constant, [(variable,low,high), ...]) enclosures."""
    if not edge_vars:
        return []
    columns,translated=internal_columns(faces,edge_vars)
    exact=transport(faces,columns,eliminate)
    rows=set()
    for form in exact:
        constant=(0,0)
        coefficients=[]
        for i,q in form:
            low,high=K.bounds(q)
            if i==-1:
                constant=low,high
            else:
                coefficients.append((translated[i],low,high))
        magnitude=max(map(abs,constant))+sum(max(abs(a),abs(b)) for _,a,b in coefficients)
        if magnitude < (1<<50):
            rows.add((*constant,tuple(sorted(coefficients))))
    return sorted(rows)
