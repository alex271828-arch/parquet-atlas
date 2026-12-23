"""Enumerate short squared-distance closing arms in all face-to-face two-fold charts."""
import argparse,json
from collections import Counter,defaultdict
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from time import monotonic

def mask(z):return sum(1<<v for v in z)
def vs(bits):
    while bits:
        bit=bits&-bits;yield bit.bit_length()-1;bits^=bit
def sigma(faces):
    neighbors=[0]*(max(max(f) for f in faces)+1);panels=[mask(f) for f in faces]
    edges=defaultdict(list)
    for i,f in enumerate(faces):
        for a,b in zip(f,f[1:]+f[:1]):edges[tuple(sorted((a,b)))].append(i)
        for v in f:neighbors[v]|=panels[i]^(1<<v)
    contact=[]
    for v in range(len(neighbors)):
        sides={}
        for i,f in enumerate(faces):
            if v in f:
                j=f.index(v);sides[f[j-1]]=(i,f[(j+1)%len(f)])
        if len(sides)!=4:continue
        w=min(sides);fs=[]
        for j in range(4):
            if w not in sides:break
            i,w=sides[w];fs.append(i)
        if len(fs)!=4 or w!=min(sides) or len(set(fs))!=4:continue
        sizes=[len(faces[i]) for i in fs]
        if sizes[:2]!=sizes[2:] or 2*sum(sizes[:2])==sizes[0]*sizes[1]:continue
        full=0
        for i in fs:full|=panels[i]
        for i,j in zip(fs,fs[1:]+fs[:1]):
            contact.append((panels[i]|panels[j],full,v,i,j))
    return neighbors,panels,edges,contact

def expand(s,edges,pp,contacts,hs,where=False):
    history=[]
    while True:
        prev=s
        for f,p in enumerate(pp):
            if p&~s and (p&s).bit_count()>=3:
                history.append(('panel',f,list(vs(p&s))));s|=p
        for a,b,v,i,j in contacts:
            if b&~s and not a&~s:
                history.append(('contact',v,i,j));s|=b
        for h in hs:
            i,j=edges[h]
            for a,b in ((i,j),(j,i)):
                if not pp[a]&~s and pp[b]&~s:
                    history.append(('fold',h,a,b));s|=pp[b]
        if prev==s:return s,history

def best_arm_pair(arms):
    # Cost and compatibility depend only on target, lift depth and sign set.
    # Retain the earliest arm in each class to preserve the original tie order.
    groups={}
    for index,(key,(depth,ops,signs)) in enumerate(arms.items()):
        target=(len(key),key[:1] if len(key)==5 else key[:2])
        groups.setdefault((target,depth,signs),(index,key,ops))
    best=None;example=None
    for (a,(i,k,p)),(b,(j,l,q)) in combinations(groups.items(),2):
        target,d,S=a;other,e,T=b
        if target==other:continue
        if i>j:i,j,k,l,p,q=j,i,l,k,q,p
        score=(len(S|T),max(d,e),min(d,e),len(S&T))
        order=(score,i,j)
        if best is None or order<best:best=order;example=(k,l,p,q)
    return None if best is None else (best[0],example)

def scan(faces,depth,terminal_edges=True,checkpoint=None):
    N,pp,E,ct=sigma(faces);hinges=sorted(h for h,idx in E.items() if len(idx)==2)
    n=len(N);c=Counter();by=[];stats=Counter()
    binding=sha256(json.dumps([faces,depth,terminal_edges],sort_keys=True).encode()).hexdigest()
    completed=0
    if checkpoint is not None and checkpoint.exists():
        saved=json.loads(checkpoint.read_text())
        if saved['binding']!=binding:raise ValueError('Changed arm-planner input')
        completed=saved['completed'];by=saved['records'];c=Counter({int(k):v for k,v in saved['counts'].items()})
    for position,hs in enumerate(combinations(hinges,2)):
        if position<completed:continue
        arms={};pairs=[];best_union={};todo={}
        for h in hs:
            for side in E[h]:
                z,ops=expand(pp[side],E,pp,ct,hs);active=frozenset(tuple(op[1]) for op in ops if op[0]=='fold');todo.setdefault((z,active),((('base',side),*ops),frozenset()))
        # Different histories with same known set can incur different active hinge costs.
        discovered=set()
        for k in range(depth+1):
            nxt={}
            for (s,active),(ops,signs) in todo.items():
                if (s,active) in discovered:continue
                discovered.add((s,active));c[k]+=1
                if len(active)==2 and terminal_edges:
                    waiting={v:tuple(vs(N[v]&s)) for v in range(n) if not(s>>v&1) and (N[v]&s).bit_count()>=3}
                    for u,v in combinations(waiting,2):
                        if not (N[u]>>v)&1:continue
                        for aa in combinations(waiting[u],3):
                            for bb in combinations(waiting[v],3):
                                key=(u,v,*aa,*bb)
                                if key not in arms:arms[key]=(k,ops,signs)
                for v in range(n):
                    if s>>v&1:continue
                    a=N[v]&s
                    if a.bit_count()<3:continue
                    if a.bit_count()>=4 and len(active)==2:
                        for K in combinations(vs(a),4):
                            key=(v,*K)
                            if key not in arms:arms[key]=(k,ops,signs)
                    if k<depth:
                        t,free=expand(s|(1<<v),E,pp,ct,hs)
                        A=active|{tuple(h[1]) for h in free if h[0]=='fold'}
                        if (t,A) not in discovered:
                            nxt.setdefault((t,A),(ops+(('sphere',v,tuple(vs(a))[:3]),*free),signs|{v}))
            todo=nxt
        if arms:
            ranks=sorted((z[0],k) for k,z in arms.items())
            best=best_arm_pair(arms)
            rec=dict(folds=hs,arms=len(arms),counts=dict(Counter(k for k,_ in ranks)))
            if best is not None:
                ss,example=best
                rec.update(score=ss,example=example,best_ties=[(K,ops) for K,(d,ops,S) in arms.items() if d<=max(ss[1:3])])
            by.append(rec)
        if checkpoint is not None:
            temp=checkpoint.with_suffix('.tmp')
            temp.write_text(json.dumps(dict(binding=binding,completed=position+1,records=by,counts=dict(c))))
            temp.replace(checkpoint)
    return dict(hinges=len(hinges),pairs=len(hinges)*(len(hinges)-1)//2,states_by_depth=dict(c),pairs_with_arms=by)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('input',type=Path);ap.add_argument('out',type=Path);ap.add_argument('--depth',type=int,default=4);ap.add_argument('--ordinary',action='store_true')
    a=ap.parse_args();raw=a.input.read_bytes();t=monotonic();out=scan(json.loads(raw)['faces'],a.depth,not a.ordinary);out['seconds']=monotonic()-t;out['face_sha256']=sha256(raw).hexdigest();out['depth']=a.depth
    a.out.write_text(json.dumps(out))
    print(out['seconds'],out['pairs'],out['states_by_depth'],len(out['pairs_with_arms']))
    print([(x['folds'],x['score'],x['example'][:2]) for x in sorted([e for e in out['pairs_with_arms'] if 'score'in e], key=lambda x:x['score'])[:24]])
