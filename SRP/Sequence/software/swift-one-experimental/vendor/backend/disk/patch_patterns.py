"""Patch construction recipes; all geometry and exterior steps are rebuilt."""
import json
from collections import deque
from catalogue import _model,_key,_piece
from plans import api
from shared_cache import locked,write

def recipe(plan):
    if len(plan['face_ids'])>=len(plan['whole_body_faces']):return None
    hinges=[s for s in plan['schedule']['witness']['steps'] if s['op']=='fold']
    if len(hinges)!=2:return None
    return dict(kind='patch',faces=plan['disk_faces'],base=plan['schedule']['face'],hinges=hinges)

def remember(plan):
    r=recipe(plan)
    if r is None:return
    with locked('patterns','patch-hinges-v1') as d:
        p=d/'patch-bank.json'
        try:rows=json.loads(p.read_text())
        except (OSError,ValueError):rows=[]
        rows=[x for x in rows if x!=r];rows.append(r);write(p,rows[-32:])

def hints():
    with locked('patterns','patch-hinges-v1') as d:
        try:return list(reversed(json.loads((d/'patch-bank.json').read_text())))
        except (OSError,ValueError):return []

def embeddings(faces,r):
    """Injective cellular embeddings, with both global orientations permitted."""
    patch=r['faces'];root=r['base'];across={}
    for i,f in enumerate(faces):
        for j,a in enumerate(f):across[a,f[(j+1)%len(f)]]=i
    edges={}
    for i,f in enumerate(patch):
        for j,a in enumerate(f):edges[a,f[(j+1)%len(f)]]=i
    for base,target in enumerate(faces):
        if len(target)!=len(patch[root]):continue
        for sign in (1,-1):
            for offset in range(len(target)):
                vertex={a:target[(offset+sign*j)%len(target)] for j,a in enumerate(patch[root])}
                face={root:base};queue=deque([root]);ok=True
                while queue and ok:
                    i=queue.popleft();f=patch[i]
                    for j,a in enumerate(f):
                        b=f[(j+1)%len(f)];other=edges.get((b,a))
                        if other is None or other in face:continue
                        u,v=vertex[b],vertex[a]
                        target_id=across.get((u,v) if sign==1 else (v,u))
                        if target_id is None or target_id in face.values():ok=False;break
                        g=patch[other];dest=faces[target_id]
                        if len(g)!=len(dest):ok=False;break
                        start=g.index(b);dest_start=dest.index(u)
                        proposal={g[(start+k)%len(g)]:dest[(dest_start+sign*k)%len(dest)] for k in range(len(g))}
                        if any(x in vertex and vertex[x]!=y for x,y in proposal.items()):ok=False;break
                        merged={**vertex,**proposal}
                        if len(set(merged.values()))!=len(merged):ok=False;break
                        vertex=merged;face[other]=target_id;queue.append(other)
                if ok and len(face)==len(patch):
                    # Check all cycles, including edges closing dual cycles.
                    for i,g in enumerate(patch):
                        dest=faces[face[i]];start=dest.index(vertex[g[0]])
                        if any(vertex[x]!=dest[(start+sign*j)%len(dest)] for j,x in enumerate(g)):ok=False;break
                    if ok:yield vertex,face

def rebuild(fs,r):
    for reverse in (False,True):
        model=_model(_key(fs),reverse);raw,labels,faces,stars,body,_=model
        for mapping,face_map in embeddings(faces,r):
            ids=sorted(face_map.values())
            if not api.balanced_disk([faces[i] for i in ids]):continue
            vertices,patch,g,extension=_piece(ids,model,reverse)
            local={v:i for i,v in enumerate(vertices)};base=ids.index(face_map[r['base']])
            want=[dict(from_face=ids.index(face_map[h['from_face']]),to_face=ids.index(face_map[h['to_face']]),edge=sorted(local[mapping[v]] for v in h['edge'])) for h in r['hinges']]
            def prefixes(known):
                yield known,[]
                grown,tail=g.grow(known)
                if grown!=known:yield grown,tail
            def match(h,w):return h['from_face']==w['from_face'] and h['to_face']==w['to_face'] and sorted(h['edge'])==w['edge']
            for initial,pre in prefixes(g.panels[base]):
                for h in g.choices(initial):
                    if not match(h,want[0]):continue
                    for middle,mid in prefixes(initial|g.panels[h['to_face']]):
                        for k in g.choices(middle):
                            if not match(k,want[1]):continue
                            end,tail=g.grow(middle|g.panels[k['to_face']])
                            if end!=g.full:continue
                            steps=pre+[h]+mid+[k]+tail
                            yield dict(face_ids=ids,disk_vertices=vertices,disk_faces=patch,disk_to_input_labels=[labels[v] for v in vertices],whole_body_faces=raw,extension=extension,schedule=dict(complete=True,face=base,seed_folds=[h['edge'],k['edge']],witness=dict(reached_vertices=len(vertices),steps=steps)))
