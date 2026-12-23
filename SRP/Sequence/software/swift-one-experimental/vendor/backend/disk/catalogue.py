"""Face-derived catalogue of two-hinge construction systems.

Sampling or truncating this catalogue is scheduling only. Individual admitted
charts must pass the ordinary independent compiler and full-domain evaluator.
"""
from collections import OrderedDict, deque
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, islice
import json

from plans import api


def _key(value):
    return json.dumps(value, separators=(',', ':'), sort_keys=True)


def chart_id(p):
    # A source hash plus these structural choices identifies the expressions;
    # compile-time metadata and arbitrary timing data cannot change the name.
    return sha256(_key([p['whole_body_faces'],p['face_ids'],p['disk_to_input_labels'],
                        p['schedule']['face'],p['schedule']['witness']['steps'],
                        p.get('extension',[])]).encode()).hexdigest()


def stages(faces):
    """A finite constructive family. Every layer can be paged independently."""
    # Alternate the whole-body order first. Follow with progressively larger
    # star disks, allowing a disk even when some exterior vertices stay free.
    return [('whole',0,False),('whole',0,True),('seed',0,False)] + [
        ('disk',size,rev) for size in range(3,len(faces),2) for rev in (False,True)
    ] + [('orders',0,False)]


@lru_cache(maxsize=4)
def _model(encoded,reverse):
    raw=json.loads(encoded);labels,faces,stars=api.normalize(raw)
    whole=api.Geometry(faces,stars,True)
    _pivots(whole,reverse)
    pieces=OrderedDict()
    return raw,labels,faces,stars,whole,pieces


def _pivots(geom,reverse):
    # Reject a *construction* when the native two-ray sphere move cannot
    # execute it. Never infer that a physical placement was impossible.
    for v,options in enumerate(geom.pivots):
        usable=[q for q in options if sum(tuple(sorted(edge)) in geom.dist
                 for edge in combinations(q[1],2)) >= 2]
        if reverse:
            usable.reverse()
        geom.pivots[v]=usable
    geom.grow.cache_clear()


def _schedules(g,base,seed_only):
    def prefixes(known):
        yield known,[]
        if not seed_only:
            grown,steps=g.grow(known)
            if known!=grown:yield grown,steps
    for initial,pre in prefixes(g.panels[base]):
        for h in g.choices(initial):
            for middle,mid in prefixes(initial | g.panels[h['to_face']]):
                for k in g.choices(middle):
                    end,tail=g.grow(middle | g.panels[k['to_face']])
                    if (end!=g.full) != seed_only:continue
                    steps=pre+[h]+mid+[k]+tail
                    yield steps,end


def _region(state, model, size, work):
    """Resume the DFS over interior stars, without rescanning earlier subsets."""
    raw,labels,faces,stars,body,pieces=model
    vertex_stars=[sum(1<<i for _,_,i in stars[v]) for v in range(body.n)]
    todo=state['todo']
    while work and todo:
        lo,left,mask=todo.pop()
        work-=1
        if left==0:
            if mask.bit_count()!=size:continue
            ids=list(api.vertices(mask))
            if api.balanced_disk([faces[i] for i in ids]):
                return ids,work
        elif lo<=body.n-left:
            # Only subsets that can attain the face count are visited.
            todo.append([lo+1,left,mask])
            nex=mask|vertex_stars[lo]
            if nex.bit_count()<=size:todo.append([lo+1,left-1,nex])
    return None,work


def _piece(ids,model,reverse):
    raw,labels,faces,stars,body,cache=model
    key=tuple(ids)
    if key not in cache:
        verts,patch,links=api.self_contained(faces,stars,ids)
        g=api.DiskGeometry(patch,links);_pivots(g,reverse)
        _,extension=body.grow(api.mask_of(verts))
        cache[key]=(verts,patch,g,extension)
        if len(cache)>32:cache.popitem(last=False)
    return cache[key]


def _for_base(kind,ids,base,model,reverse):
    raw,labels,faces,stars,body,cache=model
    if kind=='disk':
        vertices,patch,geom,extension=_piece(ids,model,reverse)
    else:
        vertices=list(range(body.n));patch=faces;geom=body;extension=[]
    for steps,end in _schedules(geom,base,kind=='seed'):
        seed=[s for s in steps if s['op']=='fold']
        local_steps=steps; local_base=base; local_ids=ids
        local_vertices=vertices; local_faces=patch; exterior=extension
        if kind=='seed':
            # This is a necessary three-panel prefix. Both hinges are already
            # present before its whole-body extension; no missing vertex is
            # silently asserted to be constructed. The full-domain native
            # screen can check closures acquired during extension.
            local_ids=sorted({base,*[s[k] for s in seed for k in ('from_face','to_face')]})
            local_vertices,local_faces,_=api.self_contained(faces,stars,local_ids)
            index={v:i for i,v in enumerate(local_vertices)}
            local_base=local_ids.index(base)
            local_steps=[dict(op='fold',edge=[index[x] for x in s['edge']],
                              from_face=local_ids.index(s['from_face']),
                              to_face=local_ids.index(s['to_face'])) for s in seed]
            exterior=steps[2:]
        sched=dict(complete=True,face=local_base,
                   seed_folds=[s['edge'] for s in local_steps if s['op']=='fold'],
                   witness=dict(reached_vertices=len(local_vertices),steps=local_steps))
        yield dict(face_ids=local_ids,disk_vertices=local_vertices,disk_faces=local_faces,
                   disk_to_input_labels=[labels[v] for v in local_vertices],schedule=sched,
                   extension=exterior,whole_body_faces=raw)


def _moves(g,known,folds):
    """Every monotone move in the final whole-body schedule language."""
    for fi,panel in enumerate(g.panels):
        if panel & ~known:
            for abc in combinations(api.vertices(known&panel),3):
                yield dict(op='panel',face=fi,anchors=list(abc)),known|panel
    for v,i,j,patch,required in g.contacts:
        if patch & ~known and required & known==required:
            yield dict(op='contact',vertex=v,faces=[i,j],patch=patch),known|patch
    if folds<2:
        for h in g.choices(known):
            yield h,known|g.panels[h['to_face']]
    for v in api.vertices(g.full^known):
        for _,abc,required,reason in g.pivots[v]:
            if required & known==required:
                yield dict(op='three_spheres',vertex=v,anchors=list(abc),
                           pivot_certificate=reason),known|1<<v


def _orders(model,state,limit,work):
    raw,labels,faces,_,g,_=model
    stack=state.setdefault('path',[]);out=[]
    while work and len(out)<limit:
        work-=1
        if not stack:
            if state['base']==len(faces):return out,None
            base=state['base'];state['base']+=1
            stack.append([g.panels[base],0,[],0])
        known,nfold,steps,j=stack[-1]
        if known==g.full:
            stack.pop()
            if nfold==2:
                sched=dict(complete=True,face=state['base']-1,
                           seed_folds=[s['edge'] for s in steps if s['op']=='fold'],
                           witness=dict(reached_vertices=g.n,steps=steps))
                out.append(dict(face_ids=list(range(len(faces))),disk_vertices=list(range(g.n)),
                                disk_faces=faces,disk_to_input_labels=labels,schedule=sched,
                                extension=[],whole_body_faces=raw))
            continue
        moves=_moves(g,known,nfold)
        choice=next(islice(moves,j,None),None)
        if choice is None:stack.pop();continue
        s,grown=choice;stack[-1][3]+=1
        stack.append([grown,nfold+(s['op']=='fold'),steps+[s],0])
    return out,state


def batch(faces,stage_index,cursor=None,limit=32,work=128):
    """Return (new plans, next JSON cursor); an empty unfinished batch is valid.

    work limits interior-subset DFS nodes and schedule/base visits. Input
    normalization and one geometry object are atomic. Resuming a busy base
    can regenerate that base's short list, but no earlier bases or interior
    subsets need to be scanned. Each piece is cached under its exact face list.
    """
    if work<1 or limit<1:raise ValueError('Positive catalogue budgets required')
    spec=stages(faces)
    if not 0<=stage_index<len(spec):return [],None
    kind,size,reverse=spec[stage_index];enc=_key(faces);model=_model(enc,reverse)
    tag=sha256(enc.encode()).hexdigest()
    if cursor is None:
        state=dict(input=tag,stage=stage_index,base=0,offset=0,
                   ids=None if kind=='disk' else list(range(len(faces))),
                   todo=[[0,(size-1)//2,0]] if kind=='disk' else [])
    else:
        if cursor['input']!=tag or cursor['stage']!=stage_index:raise ValueError('Cursor belongs to another catalogue')
        state=dict(cursor,todo=list(cursor['todo']))
    if kind=='orders':
        # Isolate caller-owned cursor frames. Entries are otherwise immutable.
        state['path']=[list(frame) for frame in state.get('path',())]
        return _orders(model,state,limit,work)
    out=[]
    while work>0 and len(out)<limit:
        if state['ids'] is None:
            state['ids'],work=_region(state,model,size,work)
            if state['ids'] is None:
                if not state['todo']:return out,None
                break
        ids=state['ids']
        if state['base']==len(ids):
            if kind!='disk':return out,None
            state.update(ids=None,base=0,offset=0);continue
        work-=1
        proposals=_for_base(kind,ids,state['base'],model,reverse)
        offset=state['offset']
        for i,p in enumerate(proposals):
            if i<offset:continue
            out.append(p);state['offset']=i+1
            if len(out)==limit:return out,state
        state.update(base=state['base']+1,offset=0)
    return out,state


def generate(faces,stage_index):
    cursor=None
    while True:
        group,cursor=batch(faces,stage_index,cursor)
        yield from group
        if cursor is None:return


def metrics(p):
    """Structural row support only. A possible matching is not a rank proof."""
    raw,labels,faces,_,_,_=_model(_key(p['whole_body_faces']),False)
    verts=[labels.index(v) for v in p['disk_to_input_labels']]
    patch=[[verts[i] for i in f] for f in p['disk_faces']]
    sc=p['schedule']; rows=[]; support={v:0 for v in patch[sc['face']]}; folds=lifts=0
    chord={tuple(sorted(e)) for f in faces for e in combinations(f,2)}
    local=[(s,verts,patch) for s in sc['witness']['steps']]
    exterior=[(s,range(len(labels)),faces) for s in p.get('extension',[])]
    for s,index,panels in local+exterior:
        op=s['op'];old=set(support);tag=0
        if op=='fold':
            used=set(panels[s['to_face']]); anchors=panels[s['from_face']]
            tag=1<<folds;folds+=1; primitive=set(combinations(sorted(used),2))
        elif op=='panel':
            used=set(panels[s['face']]);anchors=[index[i] for i in s['anchors']]
            primitive=set(combinations(sorted(used),2))
        elif op=='contact':
            used={index[i] for i in api.vertices(s['patch'])};anchors=used&old
            o=index[s['vertex']]
            primitive={e for f in panels if o in f for e in combinations(sorted(f),2)}
        else:
            v=index[s['vertex']];used={v};anchors=[index[i] for i in s['anchors']]
            primitive={tuple(sorted((v,k))) for k in anchors}
            tag=1<<(2+lifts);lifts+=1
        for v in anchors:tag |= support[v]
        for v in used-old:support[v]=tag
        for v in used-old:
            for w in support:
                e=tuple(sorted((v,w)))
                if (w in (used-old) and v>w) or e not in chord or e in primitive:continue
                dep=support[v]|support[w]
                if dep&3:rows.append((lifts,(dep>>2).bit_count(),dep&3))
    matches=[(max(a[0],b[0]),max(a[1],b[1])) for a,b in combinations(rows,2)
             if a[2]|b[2]==3]
    first,width=min(matches,default=(None,None))
    return dict(hall_rank=2 if matches else int(bool(rows)),closures=len(rows),
                first_pair_lift=first,pair_dependency_width=width,total_lifts=lifts,
                reached_vertices=len(support),body_vertices=len(labels))
