"""Enumerate short hinge cycles and vertex relabelings preserving every face."""
import argparse,json
from collections import Counter,defaultdict
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from time import monotonic

def incidence(faces):
    edges=defaultdict(list)
    for i,f in enumerate(faces):
        for a,b in zip(f,f[1:]+f[:1]):edges[tuple(sorted((a,b)))].append(i)
    if any(len(v)!=2 for v in edges.values()):raise ValueError('Need a closed edge-manifold')
    adj=defaultdict(dict)
    for e,(i,j) in edges.items():adj[i][j]=e;adj[j][i]=e
    return adj,edges

def relabelings(faces,adj,edges):
    def candidate(target,shift,sign):
        mapping={};inverse={};known={};todo=[(0,target,shift)];face_targets=set()
        while todo:
            i,j,k=todo.pop()
            if i in known:
                if known[i]!=(j,k):return None
                continue
            if j in face_targets or len(faces[i])!=len(faces[j]):return None
            a,b=faces[i],faces[j];known[i]=(j,k);face_targets.add(j)
            for e,v in enumerate(a):
                x=b[(k+sign*e)%len(b)]
                if (v in mapping and mapping[v]!=x) or (x in inverse and inverse[x]!=v):return None
                mapping[v]=x;inverse[x]=v
            for nxt,(v,w) in adj[i].items():
                x,y=mapping[v],mapping[w];other,=set(edges[tuple(sorted((x,y)))])-{j}
                if len(faces[nxt])!=len(faces[other]):return None
                r=(faces[other].index(x)-sign*faces[nxt].index(v))%len(faces[other])
                if faces[other][(r+sign*faces[nxt].index(w))%len(faces[other])]!=y:return None
                todo.append((nxt,other,r))
        if len(known)!=len(faces):raise ValueError('Disconnected faces')
        return [mapping[v] for v in sorted(mapping)]
    group=set()
    for target,f in enumerate(faces):
        if len(f)!=len(faces[0]):continue
        for shift in range(len(f)):
            for sign in (1,-1):
                perm=candidate(target,shift,sign)
                if perm is not None:group.add(tuple(perm))
    return sorted(group)

def survey(faces,limit):
    adj,edges=incidence(faces);groups=relabelings(faces,adj,edges)
    counts=Counter();examples={}
    def cycle(path):
        last=path[-1]
        for k in adj[last]:
            if k==path[0] and len(path)>=3 and path[1]<last:
                hinges=[set(adj[i][j]) for i,j in zip(path,path[1:]+[k])]
                points=set.union(*hinges)
                n=next(n for n in range(1,len(hinges)+1) if any(all(e&set(s) for e in hinges) for s in combinations(points,n)))
                key=f'{len(path)} hinges, {n} centers';counts[key]+=1;examples.setdefault(key,path)
            elif len(path)<limit and k>path[0] and k not in path:cycle(path+[k])
    for k in adj:cycle([k])
    return dict(group_order=len(groups),relabelings=groups,cycle_counts=counts,cycle_examples=examples)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('input',type=Path);p.add_argument('out',type=Path);p.add_argument('--max-length',type=int,default=9)
    a=p.parse_args();start=monotonic();raw=a.input.read_bytes();r=survey(json.loads(raw)['faces'],a.max_length)
    r.update(face_sha256=sha256(raw).hexdigest(),seconds=monotonic()-start,scope='All simple dual-face cycles up to the specified number of hinges. Centers are a minimum vertex cover of their hinge edges; incidental concurrence is not presumed.')
    a.out.write_text(json.dumps(r,indent=2));print(r['group_order'],r['cycle_counts'])
