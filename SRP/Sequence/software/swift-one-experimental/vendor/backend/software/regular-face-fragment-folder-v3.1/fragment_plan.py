"""Discover a self-contained disk, compile only its own metrics, and plan finite extension."""
import argparse
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
V1=HERE.parent/'regular-face-fold-compiler-v1'
sys.path.insert(0,str(V1))
from planner import Geometry, normalize, mask_of, vertices, compile_metric
from pivots import safe_pivot
from transfers import alternating, ProperConstruction
from compiler import Bridge, edge
from closure_pair import shortest
sys.path.insert(0,str(HERE.parent/'c49-minimum-rigid-region'))
from plan_from_faces import balanced_disk


def balanced_regions(faces,max_faces):
    """Enumerate disk candidates that are unions of the full stars of all their interior vertices."""
    stars=[0]*len(set().union(*faces))
    for i,f in enumerate(faces):
        for v in f:stars[v]|=1<<i
    def visit(chosen,lo,left,size):
        if not left:
            if chosen.bit_count()==size:
                yield chosen
            return
        for i in range(lo,len(stars)-left+1):
            update=chosen | stars[i]
            if update.bit_count()<=size:
                yield from visit(update,i+1,left-1,size)
    for interiors in range(1,(max_faces-1)//2+1):
        # For a disk with I interior vertices the rigid-panel count is balanced at F=2I+1.
        for ss in sorted(set(visit(0,0,interiors,2*interiors+1))):
            ids=list(vertices(ss))
            if balanced_disk([faces[i] for i in ids]):
                yield ids


class DiskGeometry(Geometry):
    """Use whole-body topology only to tell which cyclic stars are fully contained in this patch."""
    def __init__(self,faces,stars):
        self.faces=faces
        self.n=len(set().union(*faces))
        self.full=(1<<self.n)-1
        self.panels=list(map(mask_of,faces))
        self.contacts=[]
        for v,st in stars.items():
            ids=[j for _,_,j in st]
            if alternating([len(faces[j]) for j in ids]):
                region=0
                for j in ids:region|=self.panels[j]
                for j,k in zip(ids,ids[1:]+ids[:1]):
                    self.contacts.append((v,j,k,region,self.panels[j]|self.panels[k]))
        self.dist={}
        sides=defaultdict(list)
        self.neighbors=[0]*self.n
        for i,f in enumerate(faces):
            for j,k in combinations(range(len(f)),2):
                a,b=f[j],f[k]; pair=edge(a,b); gap=min(k-j,len(f)+j-k)
                self.dist.setdefault(pair,(len(f),gap))
                self.neighbors[a]|=1<<b;self.neighbors[b]|=1<<a
                if gap==1:sides[pair].append(i)
        self.hinges=[(a,b,pair) for pair,ids in sides.items() if len(ids)==2 for a,b in (ids,ids[::-1])]
        self.pivots=[]
        for v,nb in enumerate(self.neighbors):
            candidates=[]
            for abc in combinations(vertices(nb),3):
                why=safe_pivot(abc,v,self.dist)
                if why:
                    fixed=sum(e in self.dist for e in combinations(abc,2))
                    candidates.append((-fixed,abc,mask_of(abc),why))
            self.pivots.append(sorted(candidates))
        self.grow=lru_cache(None)(self._grow)


class DiskConstruction(ProperConstruction):
    def __init__(self,faces,stars,schedule):
        self.labels=list(range(len(set().union(*faces))))
        Bridge.__init__(self,faces,stars,[])
        self.index={i:i for i in self.labels}
        self.coords_by_size={}
        self.lengths={}
        self.face_chords=defaultdict(list)
        self.arrival={}
        self.construction=set()
        self.fourth={}
        self.schedule=schedule
        self.seed_edges=[]
        self.step=-1
        for j,f in enumerate(faces):
            for a,b in combinations(range(len(f)),2):
                key=edge(f[a],f[b]);gap=min(b-a,len(f)+a-b)
                self.face_chords[key].append((j,len(f),gap))
                self.lengths.setdefault(key,(len(f),gap))


def disk_model(faces,stars,schedule):
    system=DiskConstruction(faces,stars,schedule)
    system.run()
    rows=system.closures()
    return dict(schema='srp-proper-disk-v2',labels=system.labels,positions=[system.pos[i] for i in system.labels],
                nodes=system.c.nodes,assertions=list(dict.fromkeys(system.c.assertions)),heights=system.lift_inputs,
                seed_edges=system.seed_edges,corner_constants=system.corner_constants,closures=rows,
                faces_sha256=sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest(),
                gauge=dict(face=schedule['face'],fixed_face_normal=[0,0,1]))


def self_contained(faces,stars,ids):
    verts=sorted(set().union(*(faces[i] for i in ids)))
    local={v:j for j,v in enumerate(verts)}
    byface={f:i for i,f in enumerate(ids)}
    patch=[[local[v] for v in faces[i]] for i in ids]
    contained={local[v]:[(local[a],local[b],byface[i]) for a,b,i in star]
               for v,star in stars.items() if all(i in byface for a,b,i in star)}
    return verts,patch,contained


def alternate_schedule(geometry):
    """Choose a fast-construction chart favoring contact transfer before the second fold."""
    choices=[]
    for i,base in enumerate(geometry.panels):
        known,initial=geometry.grow(base)
        for h1 in geometry.choices(known):
            after,part=geometry.grow(known | geometry.panels[h1['to_face']])
            for h2 in geometry.choices(after):
                final,tail=geometry.grow(after | geometry.panels[h2['to_face']])
                if final!=geometry.full:
                    continue
                steps=initial+[h1]+part+[h2]+tail
                num_pivots=0
                for step in steps:
                    if step['op']!='three_spheres':
                        continue
                    abc=step['anchors']
                    pivot_units=sum(geometry.dist.get(edge(a,b),(0,0))[1]==1 for a,b in combinations(abc,2))
                    if pivot_units>=2:
                        num_pivots+=1
                contact_early=any(s['op']=='contact' for s in initial+part)
                score=(not contact_early,-num_pivots,geometry.score(i,steps))
                choices.append((score,i,steps))
    if not choices:
        return None
    _,i,steps=min(choices,key=lambda record:record[0])
    return dict(complete=True,face=i,seed_folds=[r['edge'] for r in steps if r['op']=='fold'],
                witness=dict(reached_vertices=geometry.n,steps=steps))


def locate(cycles,max_faces=25,chart="first-closures"):
    labels,faces,stars=normalize(cycles)
    body=Geometry(faces,stars,True)
    for ids in balanced_regions(faces,max_faces):
        verts,patch,links=self_contained(faces,stars,ids)
        known,extension=body.grow(mask_of(verts))
        if known!=body.full:continue
        geom=DiskGeometry(patch,links)
        schedule=alternate_schedule(geom) if chart=="early-transfer" else geom.best()
        if schedule is None:continue
        model=disk_model(patch,links,schedule)
        pair=shortest(model)
        if pair is None:continue
        plan=dict(route='self-contained disk',status='planned',global_search_complete=False,
                  face_ids=ids,body_labels=labels,disk_vertices=verts,disk_faces=patch,
                  disk_to_input_labels=[labels[v] for v in verts],schedule=schedule,
                  priority_closures=pair,extension=extension,
                  scope='All proper disk placements covered in this chart; closures not yet exhausted')
        yield plan,model


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,required=True);ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--max-faces',type=int,default=25)
    ap.add_argument('--chart',choices=('first-closures','early-transfer'),default='first-closures')
    args=ap.parse_args()
    inp=json.loads(args.input.read_text());cycles=inp['faces'] if isinstance(inp,dict) else inp
    choice=next(locate(cycles,args.max_faces,args.chart),None)
    args.out.mkdir(parents=True,exist_ok=True)
    if not choice:
        (args.out/'plan.json').write_text(json.dumps(dict(status='open',reason='no supported disk plan'))+'\n');return 3
    p,m=choice
    for name,value in [('plan',p),('disk-circuit',m)]:
        (args.out/(name+'.json')).write_text(json.dumps(value,indent=2)+'\n')
    print('faces',len(p['face_ids']),'vertices',len(p['disk_vertices']),'folds',len(m['seed_edges']),'heights',
          len(m['heights']),'closures',p['priority_closures']);return 0


if __name__=='__main__':raise SystemExit(main())
