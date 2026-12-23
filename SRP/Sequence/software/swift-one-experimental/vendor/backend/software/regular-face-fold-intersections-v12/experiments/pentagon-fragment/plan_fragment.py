"""Find a two-fold finite construction for a whole pentagon-supported subcomplex."""
from collections import deque
from itertools import combinations
from pathlib import Path
import json
import sys

HERE=Path(__file__).resolve().parent
V12=HERE.parents[1]
sys.path.insert(0,str(V12/'planner'))
from plan import normalized,topology,alternating


def pair(a,b):return tuple(sorted((a,b)))


class Pattern:
    def __init__(self,cycles):
        indexed,self.labels=normalized(cycles)
        self.faces,self.stars,self.edges=topology(indexed)
        self.core=frozenset(v for f in self.faces if len(f)==5 for v in f)
        self.support=[j for j,f in enumerate(self.faces) if set(f)<=self.core]
        self.chords={pair(a,b) for i in self.support for a,b in combinations(self.faces[i],2)}
        self.contacts={v:[i for _,_,i in star] for v,star in self.stars.items()
                       if alternating(self.faces,star) and all(i in self.support for _,_,i in star)}
        self.rows=[(j,frozenset(self.faces[j])) for j in self.support if len(self.faces[j])>3]
        self.neighbors={v:{w for w in self.core if pair(v,w) in self.chords} for v in self.core}

    def saturate(self,known):
        known=set(known);steps=[]
        while True:
            for i,f in self.rows:
                have=sorted(known&f)
                if len(have)>=3 and f-known:
                    steps.append(('panel',i,have[:3]));known.update(f);break
            else:
                for v,fs in self.contacts.items():
                    patch=set().union(*(self.faces[i] for i in fs))
                    if patch<=known:continue
                    present=[i for i in fs if set(self.faces[i])<=known]
                    hinge=next(((i,j) for i,j in combinations(present,2) if
                                len(set(self.faces[i])&set(self.faces[j]))==2),None)
                    if hinge:
                        steps.append(('contact',v,list(hinge)));known.update(patch);break
                else:return frozenset(known),steps

    def initial(self):
        # Start with a whole contact star and a free hinge on its outer boundary.
        for v,fs in self.contacts.items():
            patch=frozenset().union(*(self.faces[i] for i in fs))
            for i in fs:
                for j in self.support:
                    if j in fs:continue
                    f=self.faces[j]
                    overlap=set(self.faces[i])&set(f)
                    if len(overlap)!=2 or set(f)<=patch:continue
                    e=tuple(sorted(overlap))
                    if e not in self.edges or v in e:continue
                    seed=pair(v,self.stars[v][0][0])
                    yield dict(contact=v,base=i,target=j,seeds=[seed,e]),patch|set(f)

    def walk(self,start,max_states):
        start,first=self.saturate(start)
        todo=deque([start]);paths={start:[]}
        while todo and len(paths)<=max_states:
            known=todo.popleft()
            if known==self.core:return first+paths[known]
            choices=[(v,sorted(known&self.neighbors[v])) for v in self.core-known]
            for v,centers in sorted(choices,key=lambda t:(-len(t[1]),t[0])):
                if len(centers)<3:continue
                def score(triple):
                    return -sum(pair(a,b) in self.chords for a,b in combinations(triple,2)),triple
                triple=min(combinations(centers,3),key=score)
                more,steps=self.saturate(known|{v})
                if more not in paths:
                    paths[more]=paths[known]+[('height',v,list(triple)),*steps]
                    todo.append(more)
        return None

    def plans(self,max_states=20000):
        results=[]
        for seed,known in self.initial():
            steps=self.walk(known,max_states)
            if steps is not None:
                results.append(dict(**seed,steps=steps,heights=sum(s[0]=='height' for s in steps)))
        return sorted(results,key=lambda p:(p['heights'],len(p['steps']),p['contact'],p['seeds']))


if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--input',required=True,type=Path)
    args=ap.parse_args();raw=json.loads(args.input.read_text())
    pat=Pattern(raw['faces'] if isinstance(raw,dict) else raw);plans=pat.plans()
    print(len(plans),'successful choices')
    for p in plans[:3]:print(p)
