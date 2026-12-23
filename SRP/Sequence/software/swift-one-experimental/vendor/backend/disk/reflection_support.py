"""Exact face-incidence hypotheses for proper three-centre reflection."""
from itertools import permutations
from hashlib import sha256
from pathlib import Path
from flint import arb
import sys
_BACKEND=Path(__file__).resolve().parents[1]
if str(_BACKEND) not in sys.path:sys.path.insert(0,str(_BACKEND))
from geometric_rules import (prescribed_facts,matching_vertices,
                             equal_distance_witnesses,reflection_hypotheses,reflection_application)


def implementation_identity():
    root=Path(__file__).resolve().parent
    files=('reflection.py','reflection_support.py','compile.py','kernel.cpp','third_fold.hpp','../geometric_rules.py')
    return {name:sha256((root/name).read_bytes()).hexdigest() for name in files}


def native_identity():
    """Same dependency digest as compile.library, without building/loading it."""
    root=Path(__file__).resolve().parent;software=root.parent/'software'
    paths=[software/'c50-closure-search/contact/arms.cpp',root/'kernel.cpp',root/'third_fold.hpp',
           software/'c50-pyramid-global/algebra/linear.cpp',software/'c50-pyramid-global/algebra/slice.cpp',
           software/'c50-pyramid-global/algebra/grid.hpp',software/'c50-pyramid-global/cover/contract.cpp',
           software/'c50-pyramid-global/cover/native.cpp']
    return sha256(b''.join(path.read_bytes() for path in paths)).hexdigest()

def edge(a,b): return tuple(sorted((a,b)))
def token(n,k):
    k=min(k,n-k)
    if k==1:return (1,0)
    return {(4,2):(2,0),(5,2):(3,1),(6,2):(3,0),(6,3):(4,0)}.get((n,k))


def eligible(faces):
    """Cheap scheduling hint only; compilation proves the actual hypotheses."""
    distances={}
    for face in faces:
        for i,a in enumerate(face):
            for j in range(i+1,len(face)):
                value=token(len(face),j-i)
                if value is not None:distances[edge(a,face[j])]=value
    vertices=sorted(set().union(*faces))
    return any(equal_distance_witnesses(distances,vertices,minimum_anchors=3))

class Reflections:
    def __init__(self,faces,labels):
        self.faces=faces;self.labels=labels;self.dist={};self.sources={};self.rows=[]
        # Construction deliberately retains prescribed-only distances. Shared
        # completed facts are supplemental checks, not a change of old charts.
        self.exact_dist,_=prescribed_facts(faces,strict=False)
        for fi,f in enumerate(faces):
            for i,a in enumerate(f):
                for j in range(i+1,len(f)):
                    key=edge(a,f[j]);t=token(len(f),j-i)
                    if t is None:continue  # Unrepresented polygon chords supply no hypothesis.
                    if key in self.dist and self.dist[key]!=t:raise ValueError('Inconsistent face chords')
                    self.dist[key]=t;self.sources.setdefault(key,fi)
    @staticmethod
    def number(t):
        return (3+arb(5).sqrt())/2 if t==(3,1) else arb(t[0])
    def noncollinear(self,anchors,w):
        a,b,c=anchors;D=self.dist
        for proof in reflection_hypotheses(self.exact_dist,anchors,w):
            if proof['kind']=='prescribed_triangle':
                # Preserve the historical outward expression and saved text.
                aa,bb,cc=[self.number(D[edge(x,y)]) for x,y in ((a,b),(a,c),(b,c))]
                g=aa*bb-((aa+bb-cc)/2)**2
                if g>0:return g,proof['reason']
            elif proof['kind']=='unit_chain_phi':
                return (arb.pi()/15).sin()**2,proof['reason']
            elif proof['kind']=='equal_radius_distinct':
                return arb(0),proof['reason']
        return None
    def find(self,target,anchors,known):
        if target in known:return None
        D=self.dist
        if not set(anchors)<=known:return None
        if any(edge(target,a) not in D for a in anchors):return None
        radii=[D[edge(target,a)] for a in anchors]
        for w in matching_vertices(D,target,anchors,sorted(known-set(anchors))):
            bound=self.noncollinear(anchors,w)
            if bound is None:continue
            lower,reason=bound
            application=reflection_application(self.exact_dist,target,w,anchors)
            if application.kind!='reflection-transfer':raise ValueError('Unsupported reflection effect')
            target,w,*centres=application.operands
            support=sorted({self.sources[edge(x,a)] for x in (target,w) for a in anchors})
            support+=sorted({self.sources[edge(a,b)] for i,a in enumerate(anchors) for b in anchors[i+1:] if edge(a,b) in self.sources}-set(support))
            return dict(target=target,old=w,anchors=list(centres),lower=lower,reason=reason,source_faces=support)
        return None
    def fold(self,face,a,b,known):
        for target in face:
            if target in known:continue
            for c in sorted(known-{a,b}):
                row=self.find(target,(a,b,c),known)
                if row:return row
        return None
    def record(self,row,kind):
        self.rows.append(dict(operation=kind,target=self.labels[row['target']],old=self.labels[row['old']],
                              anchors=[self.labels[v] for v in row['anchors']],
                              noncollinearity=row['reason'],gram_lower_bound=str(row['lower']),
                              source_faces=row['source_faces']))

def eager_contacts(moves,faces,stars):
    """Pull only ready contact operations forward; no geometric guess."""
    remaining=list(moves);ordered=[];known=set();moved=0
    while remaining:
        selected=0
        if remaining[0][0]['op']=='fold':
            for j,(s,panels,vertices,face_ids,ext) in enumerate(remaining[1:],1):
                if s['op']=='contact' and all(set(panels[i])<=known for i in s['faces']):
                    selected=j;moved+=1;break
        item=remaining.pop(selected);s,panels,vertices,face_ids,ext=item;ordered.append(item)
        op=s['op']
        if op=='base':known.update(panels[s['face']])
        elif op=='fold':known.update(panels[s['to_face']])
        elif op=='panel':known.update(panels[s['face']])
        elif op=='three_spheres':known.add(vertices[s['vertex']])
        elif op=='contact':
            t=vertices[s['vertex']]
            for _,_,fi in stars[t]:known.update(faces[fi])
    return ordered,moved
