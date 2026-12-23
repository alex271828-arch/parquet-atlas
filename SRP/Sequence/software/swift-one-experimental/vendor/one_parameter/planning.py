"""Bounded construction discovery from incidence and prescribed face chords.

A selected construction is a necessary cover, not a selection of realizations.
Failure to discover or execute a construction proves nothing about the input.
"""
from itertools import combinations
from time import monotonic

def distances(faces):
    out={}
    for fi,f in enumerate(faces):
        for i,j in combinations(range(len(f)),2):
            out.setdefault(tuple(sorted((f[i],f[j]))),[]).append([len(f),j-i,fi])
    return out

def grow(faces,known,req,limit=24):
    known=set(known);steps=[];vertices=set().union(*map(set,faces))
    for _ in range(limit):
        panels=[i for i,f in enumerate(faces)if 3<=len(known.intersection(f))<len(f)]
        if panels:
            fi=min(panels,key=lambda i:(-len(set(faces[i])-known),i))
            anchors=[v for v in faces[fi]if v in known][:3]
            steps.append(dict(kind='panel',face=fi,anchors=anchors));known.update(faces[fi]);continue
        candidates=[]
        for v in vertices-known:
            anchors=sorted(a for a in known if tuple(sorted((a,v))) in req)
            if len(anchors)>=3:
                openings=sum(len(f)>3 and v in f and len(set(f)&known)==1 for f in faces)
                candidates.append((-len(anchors),-openings,v,anchors))
        if not candidates:break
        _,_,v,anchors=min(candidates);steps.append(dict(kind='sphere',vertex=v,anchors=anchors));known.add(v)
    return known,steps

def local_closure_hint(faces,known,req,seed):
    vertices=set().union(*map(set,faces));anchors={v:{a for a in known if tuple(sorted((v,a))) in req} for v in vertices-known}
    for f in faces:
        fixed=set(f)&known;unknown=set(f)-known
        if len(fixed)<2:continue
        for v in unknown:
            anchors[v].update(c for y in unknown-{v} for c in known if tuple(sorted((y,c))) in req)
    best=None
    for v,w in combinations(sorted(anchors),2):
        if tuple(sorted((v,w))) not in req:continue
        if any(v in f and w in f and len(set(f)&known)>=2 for f in faces):continue
        common=anchors[v]&anchors[w]
        if not common:continue
        finite=len(anchors[v])>=3 and len(anchors[w])>=3
        virtual=False
        if not finite:
            for q,r in ((v,w),(w,v)):
                if len(anchors[q])<3 or len(anchors[r])<2:continue
                virtual=any(q in f and len(set(f)&known&anchors[q])>=2 and any(y not in known and y not in (q,r) and tuple(sorted((r,y))) in req for y in f) for f in faces)
                if virtual:break
        if finite or virtual:
            score=(not bool(common&seed),-len((anchors[v]|anchors[w])&seed))
            if best is None or score<best:best=score
    return best

def discover(faces,seconds=.25,max_plans=8):
    start=monotonic();req=distances(faces);all_vertices=set().union(*map(set,faces));plans=[];seen=set();truncated=False
    def offer(base,seed,seed_steps,parameter,added,used):
        reached,tail=grow(faces,seed|set(added),req)
        key=(tuple(sorted(seed)),tuple(sorted(added)),tuple(parameter['edge']))
        if key in seen:return
        seen.add(key);current=set(seed)|set(added)
        used=used|{pair for pair in req if set(pair)<=seed};first=None;radicals=0;local=None
        for stage,step in enumerate([None,*tail]):
            if step is not None:
                if step['kind']=='panel':
                    ff=faces[step['face']];current.update(ff);used.update(tuple(sorted(pair))for pair in combinations(ff,2))
                else:
                    v=step['vertex'];current.add(v);radicals+=1
                    used.update(tuple(sorted((v,a)))for a in step['anchors'][:3])
            hint=local_closure_hint(faces,current,req,seed)
            if hint is not None and local is None:local=(radicals,*hint,stage)
            if any(set(pair)<=current and pair not in used for pair in req):first=(radicals,stage);break
        if first is None:return
        def chord_key(pair):
            n,k,_=req[tuple(sorted(pair))][0];k=min(k%n,n-k%n)
            return (0,1) if k==1 else (n,k)
        rational_hint=False
        if parameter['kind']=='circle':
            v=parameter['vertex'];a,b=parameter['edge']
            rational_hint=any(w not in (a,b) and all(tuple(sorted((w,k))) in req and chord_key((w,k))==chord_key((v,k)) for k in (a,b)) for w in seed)
        plans.append(dict(local_closure_cost=list(local) if local is not None else [99,True,0,99],rational_circle_hint=rational_hint,base=base,seed_steps=seed_steps,seed_vertices=sorted(seed),hinge=parameter,
            steps=tail,reached=sorted(reached),cost=[first[0],sum(s['kind']=='sphere'for s in seed_steps),-len(reached),first[1]]))
    for base in sorted(range(len(faces)),key=lambda i:(-len(faces[i]),i)):
        if monotonic()-start>seconds:truncated=True;break
        seed,seed_steps=grow(faces,faces[base],req,limit=8)
        if seed==all_vertices:continue
        for v in sorted(all_vertices-seed):
            anchors=sorted(a for a in seed if tuple(sorted((a,v)))in req)
            for a,b in combinations(anchors,2):
                offer(base,seed,seed_steps,dict(kind='circle',vertex=v,edge=[a,b]),[v],
                      {tuple(sorted((v,a))),tuple(sorted((v,b)))})
        for child,f in enumerate(faces):
            shared=set(f)&seed
            if len(shared)!=2:continue
            for i,a in enumerate(f):
                b=f[(i+1)%len(f)]
                if {a,b}!=shared:continue
                parent=next((j for j,g in enumerate(faces)if set(g)<=seed and a in g and b in g
                             and (g[(g.index(a)+1)%len(g)]==b or g[(g.index(b)+1)%len(g)]==a)),None)
                if parent is None:continue
                offer(base,seed,seed_steps,dict(kind='hinge',face=child,parent=parent,edge=[a,b]),f,
                      {tuple(sorted(pair))for pair in combinations(f,2)})
    plans.sort(key=lambda p:(p['local_closure_cost'],not p['rational_circle_hint'],p['cost'],-len(faces[p['base']]),p['hinge']['kind']!='circle',p['base'],str(p['hinge'])))
    return dict(plans=plans[:max_plans],considered=len(plans),truncated=truncated or len(plans)>max_plans,
                seconds=monotonic()-start,coverage='Each seed and one-circle construction independently covers the full input; singular branches remain explicit.')
