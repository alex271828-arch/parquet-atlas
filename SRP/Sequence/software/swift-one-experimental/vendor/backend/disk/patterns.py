"""Construction hints only: rebuild both hinges and every tail from target faces."""
import json
from catalogue import _model,_key
from shared_cache import locked,write

def recipe(plan):
    fs=plan['whole_body_faces']
    if plan['face_ids']!=list(range(len(fs))) or plan.get('extension'):return None
    hinges=[s for s in plan['schedule']['witness']['steps'] if s['op']=='fold']
    if len(hinges)!=2:return None
    return dict(base=fs[plan['schedule']['face']],hinges=[dict(parent=fs[h['from_face']],child=fs[h['to_face']],edge=h['edge']) for h in hinges])

def remember(plan):
    r=recipe(plan)
    if r is None:return
    with locked('patterns','whole-hinges-v1') as folder:
        p=folder/'bank.json'
        try:rows=json.loads(p.read_text())
        except (OSError,ValueError):rows=[]
        rows=[x for x in rows if x!=r];rows.append(r);write(p,rows[-32:])

def whole_hints():
    with locked('patterns','whole-hinges-v1') as folder:
        try:return list(reversed(json.loads((folder/'bank.json').read_text())))
        except (OSError,ValueError):return []

def rebuild_whole(fs,r):
    # Exact labeled face cycles are deliberate: a missed match is harmless.
    if r['base'] not in fs:return
    if any(h['parent'] not in fs or h['child'] not in fs for h in r['hinges']):return
    for reverse in (False,True):
        raw,labels,faces,stars,g,_=_model(_key(fs),reverse)
        base=faces.index(r['base'])
        def prefixes(known):
            yield known,[]
            grown,tail=g.grow(known)
            if grown!=known:yield grown,tail
        def match(h,w):
            return faces[h['from_face']]==w['parent'] and faces[h['to_face']]==w['child'] and sorted(h['edge'])==sorted(w['edge'])
        for initial,pre in prefixes(g.panels[base]):
            for h in g.choices(initial):
                if not match(h,r['hinges'][0]):continue
                for middle,mid in prefixes(initial|g.panels[h['to_face']]):
                    for k in g.choices(middle):
                        if not match(k,r['hinges'][1]):continue
                        end,tail=g.grow(middle|g.panels[k['to_face']])
                        if end!=g.full:continue
                        steps=pre+[h]+mid+[k]+tail
                        yield dict(face_ids=list(range(len(faces))),disk_vertices=list(range(g.n)),disk_faces=faces,disk_to_input_labels=labels,whole_body_faces=raw,extension=[],schedule=dict(complete=True,face=base,seed_folds=[h['edge'],k['edge']],witness=dict(reached_vertices=g.n,steps=steps)))


def hints():
    from patch_patterns import hints as patches
    return whole_hints()+patches()

def rebuild(fs,r):
    if r.get('kind')=='patch':
        from patch_patterns import rebuild as patch_rebuild
        yield from patch_rebuild(fs,r)
    else:yield from rebuild_whole(fs,r)
