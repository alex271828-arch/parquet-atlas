"""Topology-only planner dependency, from the v8 model and v10 holonomy."""
from collections import defaultdict


def orient(faces):
    """Check a connected closed combinatorial sphere and coherently orient its faces."""
    if not isinstance(faces,list) or any(not isinstance(f,list) for f in faces):
        raise ValueError('Expected a JSON list of face cycles')
    kinds={type(v) for f in faces for v in f}
    if kinds not in ({int},{str}):raise ValueError('Use uniformly integer or uniformly string labels')
    if not faces or any(len(f)<3 or len(set(f))!=len(f) for f in faces):
        raise ValueError('Expected face cycles with at least three distinct vertices')
    edges=defaultdict(list)
    links=defaultdict(lambda:defaultdict(list))
    for i,f in enumerate(faces):
        for j,b in enumerate(f):
            a,c=f[j-1],f[(j+1)%len(f)]
            edges[tuple(sorted((a,b)))].append((i,a<b))
            links[b][a].append(c)
            links[b][c].append(a)
    if any(len(v)!=2 for v in edges.values()) or len(links)-len(edges)+len(faces)!=2:
        raise ValueError('Expected a closed spherical 2-manifold')
    for link in links.values():
        if any(len(row)!=2 for row in link.values()): raise ValueError('Invalid vertex link')
        seen=set()
        stack=[next(iter(link))]
        while stack:
            v=stack.pop()
            if v not in seen:
                seen.add(v)
                stack.extend(link[v])
        if len(seen)!=len(link):raise ValueError('Disconnected vertex link')
    adj=defaultdict(list)
    for (i,s),(j,t) in edges.values():
        adj[i].append((j,s==t))
        adj[j].append((i,s==t))
    flip={0:False}
    todo=[0]
    while todo:
        i=todo.pop()
        for j,different in adj[i]:
            parity=flip[i]^different
            if j not in flip:
                flip[j]=parity
                todo.append(j)
            elif flip[j]!=parity:raise ValueError('Nonorientable input')
    if len(flip)!=len(faces):raise ValueError('Disconnected input')
    return [f[::-1] if flip[i] else f[:] for i,f in enumerate(faces)]


def topology(faces):
    faces=orient(faces); stars=defaultdict(dict)
    for i,f in enumerate(faces):
        for j,v in enumerate(f):
            a,b=f[(j+1)%len(f)],f[j-1]
            stars[v][a]=(b,i)
    ordered={}
    for v,star in stars.items():
        a=min(star); pairs=[]
        for _ in star:
            b,face=star[a];pairs.append((a,b,face));a=b
        if len(set(t[0] for t in pairs))!=len(star):raise ValueError('Vertex link does not close')
        ordered[v]=pairs
    edges=sorted({tuple(sorted((v,a))) for v,star in stars.items() for a in star})
    return faces,ordered,edges


def coefficient(n):
    import sympy as sp
    import z3 as z
    value=sp.cot(sp.pi/n)
    if value.is_Rational:return z.RealVal(str(value)),[]
    x=sp.Symbol('x');poly=sp.Poly(sp.minpoly(value,x),x)
    # cot(pi/n) is the largest real conjugate in the intended embedding.
    # To avoid relying on this shortcut, prove identification from an outward
    # Arb interval and match exactly one rational isolator to that interval.
    from flint import arb,ctx
    from fractions import Fraction
    intervals=poly.intervals(eps=sp.Rational(1,10000)); selected=[]
    with ctx.workprec(160):
        arg=arb.pi()/n;target=arg.cos()/arg.sin()
        for (lo,hi),multiplicity in intervals:
            L,H=Fraction(str(lo)),Fraction(str(hi)); lower=arb(L.numerator)/L.denominator;upper=arb(H.numerator)/H.denominator
            if lower<target and target<upper:selected.append((lo,hi))
    if len(selected)!=1:raise ValueError('Unable to select exact corner coefficient embedding')
    t=z.Real(f'corner_{n}');p=z.RealVal(0)
    for c in poly.all_coeffs():p=p*t+z.RealVal(str(c))
    lo,hi=selected[0]
    return t,[p==0,t>z.RealVal(str(lo)),t<z.RealVal(str(hi))]
