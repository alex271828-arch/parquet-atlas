"""Automorphisms identify results; they never restrict the realization search."""
import networkx as nx
from itertools import combinations
from algebraic import sub,det

def automorphisms(faces):
    n=1+max(v for f in faces for v in f);G=nx.Graph()
    for v in range(n):G.add_node(('v',v),kind='vertex')
    for i,f in enumerate(faces):
        G.add_node(('f',i),kind='face'+str(len(f)))
        for j,v in enumerate(f):G.add_edge(('v',v),('f',i));G.add_edge(('v',v),('v',f[(j+1)%len(f)]))
    matcher=nx.algorithms.isomorphism.GraphMatcher(G,G,node_match=lambda a,b:a['kind']==b['kind'])
    perms=set()
    def cycle(f):
        f=tuple(f);rev=f[::-1];return min([f[i:]+f[:i] for i in range(len(f))]+[rev[i:]+rev[:i] for i in range(len(f))])
    original={cycle(f) for f in faces}
    for mapping in matcher.isomorphisms_iter():
        p=tuple(mapping[('v',i)][1] for i in range(n))
        if {cycle([p[v] for v in f]) for f in faces}==original:perms.add(p)
    return sorted(perms)

def canonical(distances,perms):
    n=len(distances);pairs=list(combinations(range(n),2));text=[[x.text() for x in row] for row in distances]
    return min(tuple(text[p[a]][p[b]] for a,b in pairs) for p in perms)

def chiral(points,D,perms):
    n=len(points);base=next((q for q in combinations(range(n),4) if det(sub(points[q[1]],points[q[0]]),sub(points[q[2]],points[q[0]]),sub(points[q[3]],points[q[0]]))),None)
    if base is None:raise ValueError('not spatial')
    a,b,c,d=base;s=det(sub(points[b],points[a]),sub(points[c],points[a]),sub(points[d],points[a])).sign()
    for p in perms:
        if all(D[i][j]==D[p[i]][p[j]] for i,j in combinations(range(n),2)):
            t=det(sub(points[p[b]],points[p[a]]),sub(points[p[c]],points[p[a]]),sub(points[p[d]],points[p[a]])).sign()
            if s!=t:return False
    return True
