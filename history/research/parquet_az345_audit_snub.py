"""Count two families of raw AZ345 types without listing their members."""
from collections import Counter, defaultdict, deque
from itertools import combinations

import networkx as nx

from parquet_sixty_q27_three_triangle_regular_cores import references


def automorphisms(faces, incidences):
    successor=defaultdict(dict)
    for f in faces:
        for i,v in enumerate(f):
            successor[v][f[i-1]]=f[(i+1)%len(f)]
    rotations={}
    for v,d in successor.items():
        a=min(d)
        cycle=[a]
        while d[cycle[-1]]!=a:
            cycle.append(d[cycle[-1]])
        assert len(cycle)==len(d)
        rotations[v]=cycle
    base=min(incidences)
    perms=[]
    for edge in incidences:
        for target in (edge,edge[::-1]):
            for sign in (1,-1):
                g=dict(zip(base,target));reverse=dict(zip(target,base))
                todo=deque([base]);seen=set()
                good=True
                while todo and good:
                    u,v=todo.popleft()
                    if u in seen:
                        continue
                    seen.add(u)
                    x,y=g[u],g[v]
                    if len(rotations[u])!=len(rotations[x]):
                        good=False
                        break
                    n=len(rotations[u]);i=rotations[u].index(v);j=rotations[x].index(y)
                    for k in range(n):
                        a=rotations[u][(i+k)%n];b=rotations[x][(j+sign*k)%n]
                        if g.get(a,b)!=b or reverse.get(b,a)!=a:
                            good=False
                            break
                        g[a]=b;reverse[b]=a
                        todo.append((a,u))
                if good:
                    assert len(g)==len(rotations)
                    perms.append((g,sign))
    assert len({tuple(sorted(g.items())) for g,_ in perms})==len(perms)
    return perms


def verify():
    faces=next(fs for _,name,fs,_ in references() if name=='Snub Dodecahedron (laevo)')
    incident=defaultdict(list);stars=defaultdict(list)
    for i,f in enumerate(faces):
        for u,v in zip(f,f[1:]+f[:1]):
            incident[tuple(sorted((u,v)))].append(i)
            stars[u].append(len(f))
    assert all(sorted(row)==[3,3,3,3,5] for row in stars.values())
    graph=nx.Graph()
    graph.add_edges_from(incident)
    adjacency=nx.Graph()
    seams={}
    for edge,row in sorted(incident.items()):
        i,j=sorted(row)
        if len(faces[i])==len(faces[j])==3:
            adjacency.add_edge(i,j)
            seams[i,j]=edge
    matching=sorted(tuple(sorted(pair)) for pair in nx.max_weight_matching(adjacency,maxcardinality=True))
    assert len(matching)==40
    survivor=graph.copy()
    survivor.remove_edges_from(seams[row] for row in matching)
    assert nx.node_connectivity(survivor)>=3
    perms=automorphisms(faces,incident)
    assert len(perms)==60
    print('snub V/E/F',len(stars),len(incident),len(faces),'automorphisms by sign',
          dict(Counter(s for _,s in perms)))
    print('matching',matching)
    print('raw count lower bound from independent A merges',(2**len(matching)+len(perms)-1)//len(perms))
    def quad(ij):
        return frozenset(faces[ij[0]])|frozenset(faces[ij[1]])
    switches=[]
    for i,j in combinations(matching,2):
        p,q=quad(i),quad(j)
        e=p&q
        if len(e)!=2 or tuple(sorted(e)) not in incident:
            continue
        a,b=e&set(seams[i]),e&set(seams[j])
        if len(a)!=1 or len(b)!=1 or a==b:
            continue
        # Exchanging low/high along e on both quads yields two trapezoidal
        # words and leaves the sum of incident angles fixed at each vertex.
        fixes=sum({frozenset(g[v] for v in s) for s in (p,q)}=={p,q} for g,_ in perms)
        switches.append((fixes,i,j,sorted(e)))
    fixes,i,j,edge=min(switches)
    print('switches',len(switches),'switch with least stabilizer',i,j,edge,fixes)
    print('two-Z family lower bound',(2**(len(matching)-2)+fixes-1)//fixes)
    return matching, (i,j,edge,fixes)


if __name__=='__main__':
    verify()
