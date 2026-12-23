"""Exact reconstruction of an input-derived projective parameter cover.

This enumerates finite metric extensions at one exact real parameter. A positive
body is accepted only by the inherited proper-embedding and closed-kernel
predicate. Bodies here use fixed labels modulo all Euclidean isometries; the
public proper-motion/unlabelled equivalence conversion is a separate obligation.
"""
from itertools import combinations
from time import monotonic
from one_parameter import metric
from one_parameter.planning import distances
A=metric.A
add,sub,scale,dot,cross,norm=(getattr(metric,n) for n in ('add','sub','scale','dot','cross','norm'))
LABELED_EQUIVALENCE='Fixed vertex labels up to Euclidean isometry, including reflection.'


def pack(points):return [[v,[x.text() for x in q]] for v,q in points.items()]
def unpack(points,decode):
    if decode is None:raise ValueError('Exact checkpoint restoration needs decode_scalar')
    cache={}
    def scalar(s):
        if s not in cache:cache[s]=decode(s)
        return cache[s]
    return {v:tuple(map(scalar,q)) for v,q in points}


def requirements(faces):
    return {pair:[metric.chord(n,k) for n,k,_ in rs] for pair,rs in distances(faces).items()}


def initial(faces,plan,seed,construction,parameter):
    """Rebuild the original circle, including infinity, without divided tails."""
    h=construction[0];a,b=h['edge'];p=dict(seed)
    if 'circle_witness' in h:
        witness=h['circle_witness'];req=requirements(faces)
        def radius(k):return req[tuple(sorted((h['vertex'],k)))][0]
        u=sub(seed[b],seed[a]);length=norm(u)
        if not length:raise metric.Unresolved('coincident circle centers')
        origin=add(seed[a],scale(u,(radius(a)-radius(b)+length)/(2*length)))
        if parameter is None:p[h['vertex']]=sub(scale(origin,2),seed[witness]);return p
        # Match compiler.py's diagonal coordinate metric exactly. Its tangent
        # need not have the same scale as a Euclidean unit tangent.
        scales=tuple(next((q[i] for q in seed.values() if q[i]),A(1)) for i in range(3))
        def coords(q):return tuple(q[i]/scales[i] for i in range(3))
        weights=tuple(s*s for s in scales)
        def wd(q,r):return sum((q[i]*r[i]*weights[i] for i in range(3)),A())
        w=coords(seed[witness]);radial=sub(w,coords(origin));u=coords(u)
        tangent=tuple(x/weights[i] for i,x in enumerate(cross(u,radial)))
        d=add(tangent,scale(radial,parameter));den=wd(d,d)
        if not den:
            if not wd(radial,radial):p[h['vertex']]=origin;return p
            raise metric.Unresolved('zero original circle denominator')
        point=sub(w,scale(d,2*wd(radial,d)/den))
        p[h['vertex']]=tuple(point[i]*scales[i] for i in range(3));return p
    e,q,n,origin,radius=metric.frame(faces,plan,seed)
    if parameter is None:co,si=A(-1),A(0)
    else:co=(1-parameter*parameter)/(1+parameter*parameter);si=2*parameter/(1+parameter*parameter)
    trans=add(scale(q,co),scale(n,si))
    if h['kind']=='circle':p[h['vertex']]=add(origin,scale(trans,radius))
    else:
        f=faces[h['face']];i=f.index(a);ordered=f[i:]+f[:i]
        for v,(x,y) in zip(ordered,metric.panel(len(f))):
            point=add(p[a],add(scale(e,x),scale(trans,y)))
            if v in p and any(x!=y for x,y in zip(p[v],point)):raise metric.Excluded('hinge disagrees with seed')
            p[v]=point
    return p


def check(points,req):
    seen={}
    for v,q in points.items():
        key=tuple(x.text() for x in q)
        if key in seen:return dict(reason='coincident distinct labels',labels=[seen[key],v])
        seen[key]=v
    for (a,b),radii in req.items():
        if a in points and b in points:
            value=norm(sub(points[a],points[b]))
            if any(value!=r for r in radii):return dict(reason='incorrect prescribed chord',labels=[a,b],actual=value.text(),expected=[r.text() for r in radii])
    return None


def sphere_children(points,v,anchors,req):
    """All finite sphere intersections, or a proved empty/singular family."""
    def radius(a):return req[tuple(sorted((v,a)))][0]
    for a,b,c in combinations(anchors,3):
        u=sub(points[b],points[a]);w=sub(points[c],points[a]);normal=cross(u,w);den=norm(normal)
        if not den:continue
        # A known distinct point satisfying the same three INPUT radii is one
        # intersection. Properness permits only its reflection, derived exactly.
        witness=next((k for k in points if k!=v and k not in(a,b,c) and all(
            tuple(sorted((k,j))) in req and req[tuple(sorted((k,j)))][0]==radius(j)
            for j in (a,b,c))),None)
        if witness is not None:
            point=sub(points[witness],scale(normal,2*dot(normal,sub(points[witness],points[a]))/den))
            return [point],dict(anchors=[a,b,c],reason='properness forces reflection',witness=witness)
        uu,uw,ww=norm(u),dot(u,w),norm(w)
        ub=(radius(a)-radius(b)+uu)/2;wc=(radius(a)-radius(c)+ww)/2
        offset=add(scale(u,(ww*ub-uw*wc)/den),scale(w,(uu*wc-uw*ub)/den))
        height2=(radius(a)-norm(offset))/den
        if height2.sign()<0:return [],dict(anchors=[a,b,c],reason='negative exact squared height',height=height2.text())
        foot=add(points[a],offset)
        if not height2:return [foot],dict(anchors=[a,b,c],reason='tangent sphere intersection')
        off=scale(normal,height2.sqrt())
        return [sub(foot,off),add(foot,off)],dict(anchors=[a,b,c],reason='two exact sphere signs')
    # All centers collinear. Equalities can still exclude the family or force
    # its tangent point; a genuine remaining circle must stay OPEN.
    for a,b in combinations(anchors,2):
        u=sub(points[b],points[a]);den=norm(u)
        if not den:continue
        offset=scale(u,(radius(a)-radius(b)+den)/(2*den));foot=add(points[a],offset)
        height2=radius(a)-norm(offset)
        if height2.sign()<0:return [],dict(reason='collinear sphere intersection empty')
        if any(norm(sub(foot,points[k]))+height2!=radius(k) for k in anchors):return [],dict(reason='incompatible collinear sphere equations')
        if not height2:return [foot],dict(reason='collinear tangent point')
        return None,dict(reason='positive-dimensional collinear sphere intersection',vertex=v,anchors=anchors)
    return None,dict(reason='no independent sphere centers',vertex=v,anchors=anchors)


def next_interval_steps(faces,known,req):
    """One input-required finite extension, or no supported lookahead.

    A hint never selects an exact sign. The interval executor encloses every
    sign and treats unproved sphere noncollinearity as inconclusive.
    """
    known=set(known)
    panels=[i for i,f in enumerate(faces) if 3<=len(set(f)&known)<len(f)]
    if panels:
        fi=min(panels,key=lambda i:(-len(set(faces[i])-known),i))
        return [dict(kind='panel',face=fi,anchors=[v for v in faces[fi] if v in known][:3])]
    choices=[]
    for v in sorted(set().union(*map(set,faces))-known):
        anchors=sorted(a for a in known if tuple(sorted((v,a))) in req)
        if len(anchors)>=3:choices.append((-len(anchors),v,anchors))
    if not choices:return []
    _,v,anchors=min(choices)
    return [dict(kind='sphere',vertex=v,anchors=anchors)]


def finite_interval_steps(faces,known,req):
    """A finite lookahead schedule; each step retains every sphere sign.

    The schedule depends only on known labels and original face chords. A
    singular construction, surviving leaf or work limit is inconclusive.
    No new free parameter is introduced by this cheap lookahead.
    """
    known=set(known);steps=[]
    while True:
        following=next_interval_steps(faces,known,req)
        if not following:return steps
        step,=following;steps.append(step)
        if step['kind']=='panel':known.update(faces[step['face']])
        else:known.add(step['vertex'])


def extend(faces,points,deadline,checkpoint=None,decode_scalar=None,on_checkpoint=lambda d:None,max_nodes=1024,known_bodies=(),component_mode=False):
    import metric_reuse
    import interval_pruning
    vertices=set().union(*map(set,faces));req=None;records=None
    if checkpoint:
        if checkpoint.get('schema')!='exact-parameter-extension-v1':raise ValueError('Unknown exact extension checkpoint')
        if bool(checkpoint.get('component_mode',False))!=component_mode:raise ValueError('Changed exact extension component mode')
        # Restore only the next pending node. Decoding an entire saved frontier
        # before checking D can repeatedly consume the allowance without work.
        stack=[dict(encoded=q['points'],word=q['word']) for q in checkpoint['stack']]
        rows=list(checkpoint['rows']);bodies=list(checkpoint['bodies']);nodes=checkpoint['nodes']
    else:stack=[dict(points=points,word=[])];rows=[];bodies=[];nodes=0
    began_nodes=nodes
    def state():return dict(schema='exact-parameter-extension-v1',stack=[dict(
        points=q['encoded'] if 'encoded' in q else pack(q['points']),word=q['word'])
        for q in stack],rows=rows,bodies=bodies,nodes=nodes,component_mode=component_mode)
    # Commit before expensive exact operations: interruptions redo one pending
    # node, not all previously excluded algebraic parameters or discrete words.
    on_checkpoint(state())
    while stack and monotonic()<deadline and nodes-began_nodes<max_nodes:
        if req is None:req=requirements(faces)
        if monotonic()>=deadline:break
        task=stack[-1];word=task['word']
        if 'points' not in task:task['points']=unpack(task['encoded'],decode_scalar)
        p=task['points']
        if monotonic()>=deadline:break
        # A strict outward interval contradiction can reject before expensive
        # exact equalities. No survivor, uncertainty or exhausted work allowance
        # changes the inherited exact predicate or pending finite frontier.
        steps=(next_interval_steps if component_mode else finite_interval_steps)(faces,p,req)
        remaining=deadline-monotonic()
        if remaining<=0:break
        interval=interval_pruning.exclude_tail(faces,p,steps,max_nodes=4 if component_mode else 64,
            precision=192,seconds=min(.2,remaining),geometry=not component_mode)
        if interval['excluded']:
            bad=dict(reason='outward interval finite-extension exclusion',interval_steps=steps,interval_proof=interval)
        else:
            if monotonic()>=deadline:break
            bad=None
            if not component_mode and not steps and not vertices<=p.keys():
                # Do this once at a finite-extension frontier, before
                # opening another parameter and compiling its closures.
                from geometry_linear import exclude_partial_kernel
                bad=exclude_partial_kernel(faces,p,seconds=min(.5,deadline-monotonic()))
            if monotonic()>=deadline:break
            if bad is None:bad=check(p,req)
        if bad:
            stack.pop();rows.append(dict(word=word,status='excluded',**bad));nodes+=1;on_checkpoint(state());continue
        if monotonic()>=deadline:break
        if vertices<=p.keys():
            if component_mode:
                # A fragment has no closed surface or visibility kernel. Keep
                # every metric-valid distinct-label placement; its eventual
                # assembly must pass the ordinary whole-body classifier.
                order=sorted(vertices)
                distances=[norm(sub(p[a],p[b])).text() for a,b in combinations(order,2)]
                old=next((b for b in bodies if b['squared_distances_exact']==distances),None)
                stack.pop();nodes+=1
                if old:rows.append(dict(word=word,status='duplicate',id=old['id']))
                else:
                    info=dict(id=len(bodies)+1,kind='metric_component',admissible_body=False,
                        vertex_order=order,coordinates_exact=[[x.text() for x in p[v]] for v in order],
                        squared_distances_exact=distances)
                    bodies.append(info);rows.append(dict(word=word,status='admissible',id=info['id'],component_only=True))
                on_checkpoint(state());continue
            from reference import normalized
            from runtime import classify as classify_pose
            labels,oriented=normalized(faces);oriented=[[labels[v] for v in f] for f in oriented]
            if monotonic()>=deadline:break
            if records is None:
                records=[metric_reuse.admissible_record(faces,body,reference) for body,reference in known_bodies]
                records.extend(metric_reuse.admissible_record(faces,body,dict(kind='current_extension_bank',id=body['id'])) for body in bodies)
            if monotonic()>=deadline:break
            reused=metric_reuse.lookup(faces,p,records,deadline=deadline)
            if reused is not None:
                status,info='admissible',reused['body']
            else:
                if monotonic()>=deadline:break
                status,info=classify_pose(oriented,p,deadline)
            if status=='open' and monotonic()>=deadline:break
            stack.pop();nodes+=1
            if status=='admissible':
                old=next((b for b in bodies if b['squared_distances_exact']==info['squared_distances_exact']),None)
                reuse_proof=dict(metric_reuse=reused['proof']) if reused is not None else {}
                if old:rows.append(dict(word=word,status='duplicate',id=old['id'],**reuse_proof))
                else:
                    info=dict(info,id=len(bodies)+1);bodies.append(info);rows.append(dict(word=word,status=status,id=info['id'],**reuse_proof))
                    records.append(metric_reuse.admissible_record(faces,info,dict(kind='current_extension_bank',id=info['id'])))
            elif status in ('open','excluded'):rows.append(dict(word=word,status=status,reason=info))
            else:raise ValueError('Unknown exact geometry verdict')
            on_checkpoint(state());continue
        panels=[i for i,f in enumerate(faces) if 3<=len(set(f)&p.keys())<len(f)]
        if panels:
            fi=min(panels,key=lambda i:(-len(set(faces[i])-p.keys()),i));anchors=[v for v in faces[fi] if v in p][:3]
            if monotonic()>=deadline:break
            try:
                placed=metric.anchored_face(faces[fi],anchors,p);new=dict(p)
                for v,q in placed.items():
                    if v in p and any(x!=y for x,y in zip(p[v],q)):raise metric.Excluded('panel disagrees with a known corner')
                    new[v]=q
                stack.pop();stack.append(dict(points=new,word=word+[dict(face=fi)]))
            except metric.Excluded as e:stack.pop();rows.append(dict(word=word,status='excluded',reason=str(e)))
            except metric.Unresolved as e:stack.pop();rows.append(dict(word=word,status='open',reason=str(e),points=pack(p)))
            nodes+=1;on_checkpoint(state());continue
        choices=[]
        for v in sorted(vertices-p.keys()):
            anchors=sorted(a for a in p if tuple(sorted((v,a))) in req)
            if len(anchors)>=3:choices.append((-len(anchors),v,anchors))
        selected=None;singular=[]
        for _,v,anchors in sorted(choices):
            if monotonic()>=deadline:break
            children,why=sphere_children(p,v,anchors,req)
            if children is not None:selected=(v,children,why);break
            singular.append(why)
        if selected is None:
            if monotonic()>=deadline:break
            stack.pop();rows.append(dict(word=word,status='open',reason='no finite exact extension',singular=singular,points=pack(p)));nodes+=1;on_checkpoint(state());continue
        v,children,why=selected;stack.pop();nodes+=1
        if not children:rows.append(dict(word=word,status='excluded',vertex=v,**why))
        for sign,q in reversed(list(enumerate(children))):stack.append(dict(points=p|{v:q},word=word+[dict(vertex=v,branch=sign)]))
        on_checkpoint(state())
    complete=not stack and not any(row['status']=='open' for row in rows)
    saved=state() if stack else None
    return dict(status=('admissible' if bodies else 'excluded') if complete else 'open',excluded=complete and not bodies,
        complete=complete,terminal_open=not complete and not stack,bodies=bodies,rows=rows,nodes=nodes,
        checkpoint=saved,equivalence=LABELED_EQUIVALENCE)


def reconstruct(faces,plan,seed,construction,parameter,deadline,checkpoint=None,decode_scalar=None,on_checkpoint=lambda d:None,max_nodes=1024,known_bodies=(),component_mode=False):
    if checkpoint:points={}
    else:
        if monotonic()>=deadline:raise TimeoutError('Exact initial reconstruction allowance exhausted')
        try:points=initial(faces,plan,seed,construction,parameter)
        except (metric.Excluded,metric.Unresolved,ArithmeticError) as e:
            excluded=isinstance(e,metric.Excluded)
            return dict(status='excluded' if excluded else 'open',excluded=excluded,complete=excluded,
                terminal_open=not excluded,bodies=[],rows=[dict(status='excluded' if excluded else 'open',reason=str(e))],
                nodes=0,checkpoint=None,equivalence=LABELED_EQUIVALENCE)
    return extend(faces,points,deadline,checkpoint,decode_scalar,on_checkpoint,max_nodes,known_bodies,component_mode)
