"""Face-derived finite sphere lifts and a two-hinge necessary-equation solver."""
from collections import Counter
from functools import lru_cache
from itertools import combinations
import hashlib
import json
from pathlib import Path
import sys
from time import monotonic

ROOT=Path(__file__).resolve().parent
SOFTWARE=ROOT/'software'
EQUIVALENCE='fixed labels up to Euclidean isometries, including reflection'
SCOPE='properly embedded regular-panel sphere with a nonempty closed visibility kernel'

def face_key(faces):
    return hashlib.sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest()

def save(path,data):
    tmp=path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data,indent=2)+'\n')
    tmp.replace(path)

def bars(faces):
    return {tuple(sorted((a,b))) for face in faces for a,b in combinations(face,2)}

def neighbors(known,v,links):
    return sorted(k for k in known if tuple(sorted((k,v))) in links)

def finite_plan(faces):
    base=max(range(len(faces)),key=lambda i:len(faces[i]))
    known=set(faces[base]);remaining=set().union(*map(set,faces))-known
    links=bars(faces);steps=[]
    while remaining:
        found=None
        for v in sorted(remaining):
            for anchors in combinations(neighbors(known,v,links),3):
                if all(tuple(sorted(e)) in links for e in combinations(anchors,2)):
                    found=v,anchors;break
            if found:break
        if not found:return None
        v,anchors=found;known.add(v);remaining.remove(v);steps.append([v,*anchors])
    return dict(route='finite',base=base,sphere_pivots=steps,faces_sha256=face_key(faces))

@lru_cache(maxsize=1)
def exact_modules():
    v8=SOFTWARE/'regular-face-enumerator-v8'
    sys.path.insert(0,str(v8))
    from runtime import load_z3
    z=load_z3()
    from universal_exact import model,geometry
    return z,model,geometry

def fixed_geometry(faces,points,deadline,require_exposure=False):
    z,_,g=exact_modules()
    vol=z.simplify(sum(g.dot(points[f[0]],g.cross(points[f[j]],points[f[j+1]])) for f in faces for j in range(1,len(f)-1)))
    if g.zero(vol):return 'excluded',dict(reason='zero signed volume')
    # At fixed algebraic coordinates each separator is a small homogeneous
    # linear problem. Exact Gordan certificates avoid a joint nonlinear solve.
    oriented=faces if g.positive(vol) else [f[::-1] for f in faces]
    separators={}
    for name,rows in g.geometry(points,oriented):
        if name=='strict_star' or name.startswith('expose_'):continue
        if deadline is not None and monotonic()>=deadline:return 'open',dict(reason='allowance expired during face separation')
        ok,witness=g.separate(rows)
        if not ok:return 'excluded',dict(reason=name,witness=witness)
        separators[name]=witness
    normals=[];offsets=[]
    for f in oriented:
        a,b,c=[points[v] for v in f[:3]]
        normal=g.cross(g.sub(b,a),g.sub(c,a))
        normals.append(normal);offsets.append(g.dot(normal,a))
    def allowed(v):
        return all(not g.positive(g.dot(n,v)-b) for n,b in zip(normals,offsets))
    center=[g.S(sum(p[j] for p in points.values())/len(points)) for j in range(3)]
    if not allowed(center):
        # Any visibility center is in the body's bounding box. A nonempty
        # bounded polyhedron, including a flat one, has a vertex with three
        # linearly independent active rows. Try every such triple.
        for j in range(3):
            pts=[p[j] for p in points.values()]
            low=high=pts[0]
            for x in pts[1:]:
                if g.positive(low-x):low=x
                if g.positive(x-high):high=x
            for s,b in ((1,high),(-1,-low)):
                normals.append([g.Q(s if i==j else 0) for i in range(3)]);offsets.append(b)
        center=None
        for inds in combinations(range(len(normals)),3):
            if deadline is not None and monotonic()>=deadline:return 'open',dict(reason='allowance expired during closed-kernel vertex search')
            trial=g.solve_linear([normals[i] for i in inds],[offsets[i] for i in inds])
            if trial is not None and allowed(trial):center=trial;break
        if center is None:return 'excluded',dict(reason='empty bounded closed-kernel polyhedron')
    margins=[g.S(b-g.dot(n,center)) for n,b in zip(normals[:len(oriented)],offsets)]
    evidence=dict(visibility_center=[x.sexpr() for x in center],face_margins=[x.sexpr() for x in margins],
            signed_volume_times_six=g.S(vol if g.positive(vol) else -vol).sexpr(),
            face_pair_separators=separators,oriented_faces=oriented)
    exposure={}
    for v,p in points.items():
        if deadline is not None and monotonic()>=deadline:
            if require_exposure:return 'open',dict(reason='allowance expired during required exposure test')
            break
        ok,witness=g.separate([g.sub(p,q) for k,q in points.items() if k!=v])
        exposure[str(v)]=dict(exposed=ok,witness=witness)
        if require_exposure and not ok:return 'excluded',dict(reason='a label lacks strict convex-hull exposure',vertex=v,witness=witness)
    evidence.update(vertex_exposure=exposure,all_vertices_exposed=all(x['exposed'] for x in exposure.values()) if len(exposure)==len(points) else None)
    return 'admissible',evidence

def finite_solve(faces,out,deadline,max_words,require_exposure,old=None):
    z,m,g=exact_modules();faces=m.orient(faces)
    build=g.construction(faces,m.turn)
    if build is None:return summary('open',[],['No noncollinear fully measured sphere schedule was constructed.'])
    if isinstance(build,dict):return dict(summary('absent',[],[]),contradiction=build)
    fixed,ops,lengths=build;nonflat=[step for step in ops if not g.zero(step[-1])]
    # The reflected sign words are inexpensive on this route. We visit them all
    # and identify labeled metrics exactly, avoiding assumptions about symmetry.
    total=1<<len(nonflat);records=[];poses=[];open_words=[];past={}
    if old is not None:
        ledger=out/'finite.json'
        if old.get('ledger_sha256')!=hashlib.sha256(ledger.read_bytes()).hexdigest():raise ValueError('Changed finite ledger')
        prev=json.loads(ledger.read_bytes());past={r['word']:r for r in prev['records'] if r.get('status')!='open'}
        poses=old['realizations'][:]
    metrics=[tuple(p['squared_distances_exact']) for p in poses];new=0
    for word in range(total):
        if word in past:
            records.append(past[word]);continue
        if new>=max_words:break
        new+=1
        if deadline is not None and monotonic()>=deadline:break
        points=fixed.copy();bits=word
        for v,a,b,c,k,l,h in ops:
            U,V=g.sub(points[b],points[a]),g.sub(points[c],points[a])
            if not g.zero(h):
                if bits&1:h=-h
                bits>>=1
            points[v]=[g.S(x+k*u+l*t+h*n) for x,u,t,n in zip(points[a],U,V,g.cross(U,V))]
        failed=None
        for (a,b),required in lengths.items():
            w=g.sub(points[a],points[b]);delta=g.S(g.dot(w,w)-required)
            if not g.zero(delta):failed=dict(labels=[a,b],difference=delta.sexpr());break
        if failed:
            records.append(dict(word=word,failed_chord=failed));continue
        vertices=sorted(points);metric=[]
        for a,b in combinations(vertices,2):
            q=g.sub(points[a],points[b]);metric.append(g.S(g.dot(q,q)))
        # Z3's simplified algebraic numerals use their minimal polynomial and
        # real root index, including after a restart.
        metric_key=tuple(x.sexpr() for x in metric)
        matched=next((j for j,row in enumerate(metrics) if metric_key==row),None)
        if matched is not None:
            records.append(dict(word=word,pose=matched+1));continue
        status,evidence=fixed_geometry(faces,points,deadline,require_exposure)
        if status=='admissible':
            metrics.append(metric_key);poses.append(dict(id=len(metrics),vertex_order=vertices,
                coordinates_exact=[[x.sexpr() for x in points[v]] for v in vertices],
                squared_distances_exact=[x.sexpr() for x in metric],geometry=evidence))
            records.append(dict(word=word,pose=len(metrics)))
        else:
            records.append(dict(word=word,status=status,geometry=evidence))
            if status=='open':open_words.append(word)
    # Preserve previously decided words beyond an interruption or a formerly
    # open branch. Missing half-open word ranges are explicit and disjoint.
    known={r['word']:r for r in records};known={**past,**known};records=[known[w] for w in sorted(known)]
    pending=[];next_word=0
    for row in records:
        if row['word']>next_word:pending.append(dict(untested=[next_word,row['word']]))
        next_word=row['word']+1
    if next_word<total:pending.append(dict(untested=[next_word,total]))
    if open_words:pending.append(dict(undecided_words=open_words))
    save(out/'finite.json',dict(scope=SCOPE,equivalence=EQUIVALENCE,base_coordinates={str(v):[x.sexpr() for x in p] for v,p in fixed.items()},
        signed_words=total,construction=[[*op[:4],*[x.sexpr() for x in op[4:]]] for op in ops],records=records))
    return dict(summary('open' if pending else ('enumerated' if poses else 'absent'),poses,pending),evidence=['finite.json'],
                ledger_sha256=hashlib.sha256((out/'finite.json').read_bytes()).hexdigest())

def summary(status,poses,pending):
    return dict(status=status,complete=status in ('absent','enumerated'),scope=SCOPE,equivalence=EQUIVALENCE,
                realizations=poses,found_count=len(poses),accepted_count=len(poses) if status in ('enumerated','absent') else None,
                open_obligations=pending)

def plan(faces,*,max_lifts=4,max_extension_lifts=12):
    if not faces:return []
    selected=[]
    candidate=finite_plan(faces)
    if candidate:selected.append(candidate)
    if not candidate:
        from general_folds import chart_plan
        other=chart_plan(faces,max_lifts,max_extension_lifts=max_extension_lifts)
        if other:selected.append(other)
    return selected

def covers_body(selection,vertices):
    return (selection['route']=='finite' or
            set(selection.get('extension_vertices',selection.get('covered_vertices',())))==vertices)

def solve(faces,selection,out,*,seconds=30,max_depth=6,max_words=65536,max_cells=4096,max_candidates=128,require_exposure=False):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    if isinstance(selection,list):
        if not selection:
            result=summary('open',[],['No finite seed or pair of independent physical hinge axes with two closing chords was discovered.'])
            result.update(route='general folds',faces_sha256=face_key(faces),reason='No supported construction')
            save(out/'result.json',result);return result
        selection=selection[0]
    stamp=dict(faces_sha256=face_key(faces),selection=selection,require_exposure=require_exposure)
    manifest=out/'route.json';old=None
    if manifest.exists():
        if json.loads(manifest.read_bytes())!=stamp:raise ValueError('Different face list, schedule or scope on continuation')
        if (out/'result.json').exists():
            old=json.loads((out/'result.json').read_bytes())
            if old.get('complete'):return old
    elif any(out.iterdir()):raise ValueError('Cannot bind a nonempty general-route directory.')
    else:save(manifest,stamp)
    if seconds<0 or max_words<1 or max_cells<1 or max_candidates<1 or max_depth<0:raise ValueError('Invalid work allowance')
    if selection.get('faces_sha256')!=face_key(faces):raise ValueError('Wrong face list for route')
    begin=monotonic();deadline=begin+seconds if seconds else None
    if selection['route']=='finite':
        if finite_plan(faces)!=selection:raise ValueError('Finite plan differs from face incidences')
        result=finite_solve(faces,out,deadline,max_words,require_exposure,old)
    elif selection['route']=='two_hinges':
        from general_folds import chart_plan,fold_solve
        if chart_plan(faces,selection['signed_lifts'],selection['hinges'],selection['extension_lift_limit'])!=selection:
            raise ValueError('The selected hinge equations do not match this face list')
        if covers_body(selection,set().union(*map(set,faces))):
            from general_exact_folds import exact_solve
            result=exact_solve(faces,selection,out,deadline,max_candidates,require_exposure,old)
        else:
            result=fold_solve(faces,selection,out,deadline,max_depth,max_cells,max_words,old)
    else:raise ValueError('Unknown general route')
    result.setdefault('reason',('Every compatible labeled metric was enumerated and tested.' if result['status']=='enumerated'
                               else 'All placements were excluded.' if result['status']=='absent'
                               else 'The remaining whole-body possibilities are open.'))
    result.update(seconds=monotonic()-begin,require_exposure=require_exposure,route=selection['route'],faces_sha256=face_key(faces),independent_replay=False)
    save(out/'result.json',result);return result
