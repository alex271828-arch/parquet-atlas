"""Enumerate zero-one length assignments on recorded PP types and inspect the quotients.
Diagnostic only. No catalogue completeness assumption is used for the calculations.
"""
from collections import Counter, defaultdict
from itertools import product
import gzip,json
from compare import SOURCE,equations


def binary(faces):
    sides,root,sums,parts=equations(faces)
    names={e:root(e) for e in sides if e[0]<e[1]}
    classes=sorted(set(names.values()))
    fixed={root(tuple(sorted(e))):1 for e,k in sides.items() if k=='P'}
    constraints=[]
    for a,b,c in sums:
        ids=[root(x) for x in (a,b,c)]
        allowed=[]
        for t in [(0,0,0),(1,1,0),(1,0,1)]:
            row=dict(zip(ids,t))
            if all(row[j]==k for j,k in zip(ids,t)):
                allowed.append(row)
        constraints.append(allowed)
    def solve(guess):
        while True:
            more=False
            best=None
            for row in constraints:
                rem=[a for a in row if all(guess.get(x,k)==k for x,k in a.items())]
                if not rem:return
                if len(rem)==1:
                    if rem[0].keys() - guess.keys():
                        guess.update(rem[0])
                        more=True
                elif best is None or len(rem)<len(best):best=rem
            if not more: break
        if best is None:
            free=[x for x in classes if x not in guess]
            for t in product(range(2),repeat=len(free)):
                full={**guess,**dict(zip(free,t))}
                yield {e:full[x] for e,x in names.items()}
        else:
            for o in best:yield from solve({**guess,**o})
    yield from solve(fixed)


def quotient(faces,lengths):
    parent={x:x for e in lengths for x in e}
    def root(x):
        while parent[x]!=x:x=parent[x]
        return x
    for (x,y),l in lengths.items():
        if not l:parent[root(y)]=root(x)
    assert all(bool(l)==(root(x)!=root(y)) for (x,y),l in lengths.items())
    result=[]
    for v,w in faces:
        q=[root(x) for i,x in enumerate(v) if root(x)!=root(v[i-1])]
        if len(q)<=2:continue
        assert len(set(q))==len(q)
        if len(q)==3:w=[3]*3
        if len(q)==4:assert w[0]==w[2]
        result.append((q,w))
    return result


def verify(fs):
    darts={}
    defect=defaultdict(lambda:360)
    nxt=defaultdict(dict)
    for i,(v,w) in enumerate(fs):
        assert len(v)==len(w)
        for j,x in enumerate(v):
            y=v[(j+1)%len(v)]
            assert (x,y) not in darts
            darts[x,y]=i
            defect[x]-={3:60,4:90,5:108,6:120}[w[j]]
            nxt[x][v[j-1]]=y
    assert all(0<d<360 for d in defect.values()) and sum(defect.values())==720
    assert all((b,a) in darts for a,b in darts)
    assert len(defect)-len(darts)//2+len(fs)==2
    for x,row in nxt.items():
        y=next(iter(row))
        seen=set()
        while y not in seen:
            seen.add(y)
            y=row[y]
        assert len(seen)==len(row)>=3
    for i,(v,w) in enumerate(fs):
        for j,(u,_) in enumerate(fs[:i]):
            m=set(v)&set(u)
            if len(m)<2:continue
            assert len(m)==2
            x,y=m
            assert {darts[x,y],darts[y,x]}=={i,j}
    return darts


def canonical(fs):
    d=verify(fs)
    # Compare corner-numbered, angle-labelled face walks in both senses.
    def generate(start,x,sign):
        ids={}
        queue=[(start,x)]
        seen={start}
        code=[]
        for i,y in queue:
            v,w=fs[i]
            j=v.index(y)
            r=[]
            for k in range(len(v)):
                j0=(j+sign*k)%len(v)
                a,b=v[j0],v[(j0+sign)%len(v)]
                num=ids.setdefault(a,len(ids))
                r.append((num,w[j0]))
                f=d[b,a] if sign==1 else d[a,b]
                if f not in seen:
                    seen.add(f)
                    queue.append((f,b))
            code.append(tuple(r))
        assert len(queue)==len(fs)
        return tuple(code)
    flags=[]
    for i,(v,w) in enumerate(fs):
        for j,x in enumerate(v):
            for sign in (-1,1):
                attr=[]
                for k in range(len(v)):
                    t=(j+k*sign)%len(v)
                    a,b=v[t],v[(t+sign)%len(v)]
                    f=d[b,a] if sign==1 else d[a,b]
                    attr.append((w[t],len(fs[f][0])))
                flags.append((attr,i,x,sign))
    least=min(k for k,*_ in flags)
    return min(generate(*a) for k,*a in flags if k==least)


def run(records,p,rectangles):
    choices=Counter()
    per_type=Counter()
    quotients=defaultdict(set)
    total=0
    minimum=Counter()
    high=Counter()
    for key,t in records.items():
        if t['pentagons']!=p:continue
        fs=t['faces']
        if any(4 in w for _,w in fs)!=rectangles:continue
        total+=1
        found=set()
        n=0
        for a in binary(fs):
            n+=1
            q=quotient(fs,a)
            code=canonical(q)
            found.add(code)
            quotients[code].add(key)
        choices[n]+=1
        per_type[len(found)]+=1
        assert found
        reduced=min(found,key=lambda c:(sum(w==4 for f in c for _,w in f),len(c),c))
        minimum[reduced]+=1
        if len({x for v,w in fs for x in v})>=40:high[reduced]+=1
    result=dict(total=total,assignments=sorted(choices.items()),different_quotients_per_type=sorted(per_type.items()),distinct=len(quotients),quotients=[])
    for code,ids in sorted(quotients.items(),key=lambda a:(-len(a[1]),a[0])):
        count=Counter(len(f) for f in code)
        r=sum(w==4 for f in code for _,w in f)//4
        result['quotients'].append(dict(V=len({i for f in code for i,w in f}),T=count[3],A=count[4]-r,R=r,P=count[5],sources=len(ids),selected=minimum[code],selected_high=high[code],faces=[[[i for i,w in f],[w for i,w in f]] for f in code]))
    return result


if __name__=='__main__':
    records=json.load(gzip.open(SOURCE))['types']
    result={str(p)+('R' if rectangles else ''):run(records,p,rectangles)
            for p in (12,11) for rectangles in (False,True)}
    result['controls']=dict()
    for p in [10,9]:
        result['controls'][p]=sorted(Counter(sum(1 for _ in binary(t['faces']))
            for t in records.values() if t['pentagons']==p and not any(4 in w for v,w in t['faces'])).items())
    print(json.dumps(result,indent=2))
