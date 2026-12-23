"""Enumerate complete two-hinge disk charts; geometry is tested separately."""
from pathlib import Path
import sys, json, collections,itertools,time
HERE=Path(__file__).resolve().parent
V1=HERE.parent
FRAG=V1/'software/regular-face-fragment-folder-v3.1'
sys.path[:0]=[str(FRAG),str(FRAG/'cover')]
import fragment_plan as api
from flint import ctx

def twofold_schedules(geom,max_spheres):
    """Try both prompt hinges and hinges after regular-panel/sphere propagation."""
    def prefixes(known):
        yield known,[]
        grown,steps=geom.grow(known)
        if grown!=known:yield grown,steps
    for base,panel in enumerate(geom.panels):
        for initial,first_steps in prefixes(panel):
            for h in geom.choices(initial):
                after=initial|geom.panels[h['to_face']]
                for middle,middle_steps in prefixes(after):
                    for k in geom.choices(middle):
                        final,tail=geom.grow(middle|geom.panels[k['to_face']])
                        if final!=geom.full:continue
                        steps=first_steps+[h]+middle_steps+[k]+tail
                        if sum(s['op']=='three_spheres' for s in steps)>max_spheres:continue
                        yield dict(complete=True,face=base,seed_folds=[h['edge'],k['edge']],witness=dict(reached_vertices=geom.n,steps=steps))

def complete_plans(raw,max_faces=25,max_spheres=7):
    labels,faces,stars=api.normalize(raw)
    body=api.Geometry(faces,stars,True)
    # Census partitions depend only on combinatorics. A single suitable disk is a necessary subproblem.
    for ids in api.balanced_regions(faces,max_faces):
        V,patch,links=api.self_contained(faces,stars,ids)
        known,extension=body.grow(api.mask_of(V))
        if known!=body.full:continue
        g=api.DiskGeometry(patch,links)
        for sched in twofold_schedules(g,max_spheres):
            yield dict(face_ids=ids,body_labels=labels,disk_vertices=V,disk_faces=patch,disk_to_input_labels=[labels[v] for v in V],schedule=sched,extension=extension,whole_body_faces=raw),g,links

def score(plan,g):
    steps=plan['schedule']['witness']['steps']
    known=set(g.faces[plan['schedule']['face']]);height=0;fold=0
    circuits=[]
    for s in steps:
        old=set(known);used=set()
        op=s['op']
        if op=='fold':
            fold+=1;f=g.faces[s['to_face']];known.update(f);used.update(itertools.combinations(sorted(f),2))
        elif op=='panel':
            f=g.faces[s['face']];known.update(f)
            used.update(itertools.combinations(sorted(set(s['anchors'])|(set(f)-old)),2))
        elif op=='contact':
            known.update(api.vertices(s['patch']))
            for i,f in enumerate(g.faces):
                if s['vertex'] in f and any(v not in old for v in f):
                    used.update(itertools.combinations(sorted(f),2))
        else:
            height+=1;v=s['vertex'];known.add(v);used.update(tuple(sorted((v,k))) for k in s['anchors'])
        for pair in set(g.dist)&set(itertools.combinations(sorted(known),2))-set(itertools.combinations(sorted(old),2))-used:
            circuits.append([height,fold,list(pair)])
    # Prioritize relatively early conditions involving both variables; structural scores only.
    conditions=sorted(i for i in circuits if i[1]==2)
    first=tuple([s[0] for s in conditions[:2]]+[100,100])[:2]
    return (first[1],first[0],height,len(plan['face_ids']),-len(conditions)),circuits

def signature(p):
    sc=p['schedule'];v=p['disk_to_input_labels']
    return tuple(tuple(sorted(v[k] for k in e)) for e in sc['seed_folds'])

if __name__=='__main__':
    from collections import Counter
    import argparse
    par=argparse.ArgumentParser();par.add_argument('faces',type=Path);par.add_argument('--max-faces',type=int,default=21);args=par.parse_args()
    f=json.loads(args.faces.read_bytes())['faces'];t=time.monotonic();choices=list(complete_plans(f,args.max_faces));print('enumeration',len(choices),round(time.monotonic()-t,3))
    print('patches',Counter(tuple(p['face_ids']) for p,g,l in choices))
    best=sorted([(score(p,g)[0],signature(p),i) for i,(p,g,l) in enumerate(choices)])
    for x in best[:20]:print(x,score(choices[x[2]][0],choices[x[2]][1])[1])
