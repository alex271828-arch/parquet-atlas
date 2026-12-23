"""Compile the metric of every pentagon and every triangle supported on their vertices."""
import argparse
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from time import monotonic
import json
import sys
from plan_fragment import Pattern,V12,pair

sys.path.insert(0,str(V12/'experiments/contact-algebra'))
from contact_bridge import Bridge
from plan import export


class Fragment(Bridge):
    def __init__(self,pattern,scheme):
        super().__init__(pattern.faces,pattern.stars,scheme['seeds'])
        self.pattern=pattern
        self.scheme=scheme
        self.coords_by_size={}
        self.arrival={}
        self.lengths={}
        for j in pattern.support:
            f=self.faces[j]
            for i,k in combinations(range(len(f)),2):
                gap=min(k-i,len(f)+i-k)
                self.lengths.setdefault(pair(f[i],f[k]),(len(f),gap))
        self.checks={}

    def intrinsic(self,n):
        if n not in self.coords_by_size:
            zero,one=self.c.zero,self.c.one
            x=y=dy=zero;dx=one
            ca,sa=self.angles[n]
            out=[]
            for _ in range(n):
                out.append((x,y))
                x,y=self.add(x,dx),self.add(y,dy)
                dx,dy=self.sub(self.sub(zero,self.mul(ca,dx)),self.mul(sa,dy)),self.sub(self.mul(sa,dx),self.mul(ca,dy))
            self.coords_by_size[n]=out
        return self.coords_by_size[n]

    @lru_cache(None)
    def chord(self,n,gap):
        if gap==1:return self.c.one
        if gap==2:return self.mul(self.c.two,self.sub(self.c.one,self.angles[n][0]))
        x,y=self.intrinsic(n)[gap]
        return self.add(self.mul(x,x),self.mul(y,y))

    def length(self,a,b):
        spec=self.lengths.get(pair(a,b))
        if spec is None:raise ValueError('Unknown chord')
        return self.chord(*spec)

    def affine_panel(self,fi,ids):
        f=self.faces[fi];local=self.intrinsic(len(f))
        a,b,c=(local[f.index(v)] for v in ids)
        def cross(x,y):return self.sub(self.mul(x[0],y[1]),self.mul(x[1],y[0]))
        def sub(x,y):return tuple(self.sub(a,b) for a,b in zip(x,y))
        ab,ac=sub(b,a),sub(c,a);det=cross(ab,ac)
        # The three distinct vertices of a regular polygon are noncollinear.
        P,Q,R=(self.pos[v] for v in ids)
        e,g=self.minus(Q,P),self.minus(R,P)
        for j,v in enumerate(f):
            if v in self.pos:continue
            d=sub(local[j],a)
            self.pos[v]=self.plus(P,self.plus(self.scale(self.div(cross(d,ac),det),e),
                                              self.scale(self.div(cross(ab,d),det),g)))
        self.normals[fi]=self.norm_face(fi)

    def recover_contact(self,v,faces):
        i,j=faces
        left=self.faces[i]
        self.normals[i]=self.norm_face(i);self.normals[j]=self.norm_face(j)
        shared=set(left)&set(self.faces[j])
        a,b=next((a,left[(k+1)%len(left)]) for k,a in enumerate(left)
                 if a in shared and left[(k+1)%len(left)] in shared)
        axis=self.minus(self.pos[b],self.pos[a])
        n,m=self.normals[i],self.normals[j]
        self.known[pair(a,b)]=self.dot(n,m),self.sub(self.c.zero,self.dot(axis,self.cross(n,m)))
        self.anchor_faces=set(faces)
        self.regular_contact(v)

    def construct(self):
        s=self.scheme;c=self.c
        fi,fj=s['base'],s['target']
        a,b=self.faces[fi][:2]
        self.pos[a]=(c.zero,c.zero,c.zero);self.pos[b]=self.x
        self.place_face(fi,a,b,self.z)
        self.anchor_faces={fi}
        self.regular_contact(s['contact'])
        self.cross_face(fi,fj,*s['seeds'][1])
        fixed=set()
        def mark_faces(indices):
            for i in indices:fixed.update(pair(a,b) for a,b in combinations(self.faces[i],2))
        mark_faces([fj,*self.pattern.contacts[s['contact']]])
        def register():
            level=len(self.lift_inputs)
            for v in self.pos:self.arrival.setdefault(v,level)
            for e in sorted(self.pattern.chords):
                if e not in fixed and e not in self.checks and set(e)<=self.pos.keys():
                    self.checks[e]=dict(edge=e,depth=level)
        register()
        for op,v,refs in s['steps']:
            if op=='height':
                self.tri(v,refs)
                fixed.update(pair(v,w) for w in refs)
            elif op=='panel':
                self.affine_panel(v,refs)
                mark_faces([v])
            elif op=='contact':
                self.recover_contact(v,refs)
                mark_faces(self.pattern.contacts[v])
            else:raise ValueError(op)
            register()
        if set(self.pos)!=self.pattern.core:raise ArithmeticError('Missing pentagon vertex')
        # All prescribed distances are retained, including constraints that were
        # already used to generate a point or deploy a rigid face.
        rows=[]
        for fid in self.pattern.support:
            face=self.faces[fid]
            for i,j in combinations(range(len(face)),2):
                a,b=pair(face[i],face[j]);gap=min(j-i,len(face)+i-j)
                d=self.minus(self.pos[a],self.pos[b])
                rows.append(dict(face=fid,edge=[a,b],lhs=self.dot(d,d),rhs=self.chord(len(face),gap)))
        return rows


def choose(pat,requested):
    plans=pat.plans()
    if requested:
        plans=[p for p in plans if list(map(list,p['seeds']))==requested]
    if not plans:return None
    return plans[0]


def compile_fragment(cycles,requested=None):
    tic=monotonic()
    pat=Pattern(cycles)
    scheme=choose(pat,requested)
    if scheme is None:return None,None,dict(applicable=False,reason='No complete supported two-fold plan within the planning budget')
    m=Fragment(pat,scheme);checks=m.construct()
    info=dict(schema='pentagon-fragment-v1',applicable=True,
        faces_sha256=sha256(json.dumps(cycles,separators=(',',':')).encode()).hexdigest(),
        labels=pat.labels,scheme=scheme,seed_edges=[[pat.labels[v] for v in e] for e in scheme['seeds']],
        support=pat.support,pentagon_indices=[i for i in pat.support if len(pat.faces[i])==5],
        core=sorted(pat.core),remaining_vertices=sorted(set(pat.stars)-pat.core),
        degrees_of_freedom_before_closure=2,heights=m.lift_inputs,
        maximum_height_words=1<<len(m.lift_inputs),number_of_gates=len(m.c.nodes),
        residual_schedule=list(m.checks.values()),all_face_chords=checks,
        build_seconds=monotonic()-tic,exhaustive_solve=False)
    return m,checks,info


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',required=True,type=Path)
    p.add_argument('--out',required=True,type=Path)
    p.add_argument('--seeds',type=json.loads,help='Two edges, using original labels, e.g. [[2,8],[9,16]]')
    args=p.parse_args()
    data=json.loads(args.input.read_text());cycles=data['faces'] if isinstance(data,dict) else data
    requested=args.seeds
    if requested:
        labels=sorted(set().union(*map(set,cycles)))
        requested=[sorted(labels.index(v) for v in e) for e in requested]
    model,checks,info=compile_fragment(cycles,requested)
    args.out.mkdir(parents=True,exist_ok=True)
    (args.out/'fragment.json').write_text(json.dumps(info,indent=2)+'\n')
    if model is None:print(json.dumps(info));return 3
    modeldata=dict(schema=info['schema'],nodes=model.c.nodes,assertions=model.c.assertions,
                   heights=model.lift_inputs,position_gates=model.pos,faces_sha256=info['faces_sha256'],
                   physical_corner_constants=model.corner_constants,seed_edges=info['seed_edges'],
                   scope='necessary for admissible full bodies; all supported face metrics are imposed by the chord rows')
    (args.out/'circuit.json').write_text(json.dumps(modeldata)+'\n')
    print('faces',len(info['support']),'vertices',len(info['core']),'seeds',info['seed_edges'],
          'heights',len(info['heights']),'overlap tests',info['residual_schedule'],
          'seconds',round(info['build_seconds'],3))
    return 0

if __name__=='__main__':raise SystemExit(main())
