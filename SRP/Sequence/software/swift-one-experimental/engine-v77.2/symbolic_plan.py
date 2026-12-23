"""Lower the independent safe planner to the preserved symbolic compiler.

No call is made to its bounded discovery or capped seed enumerator. A checked
trivalent hinge is represented by three spheres and an affine regular panel;
both algebraic signs remain in the symbolic quadratic extension. Finite seeds
use runtime.children, which enumerates all signs with no branch-count limit.
This adapter establishes representational coverage, not finite algebraic roots.
"""
from hashlib import sha256
from itertools import combinations
import json
from time import monotonic
import structural


def _face_digest(faces):
    return sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest()


def lower_steps(faces, steps, known, data=None):
    data = structural.prepare(faces) if data is None else data
    known = set(known)
    lowered = []
    for ordinal, step in enumerate(steps):
        kind = step['kind']
        if kind == 'panel':
            fi = step['face']; anchors = step['anchors']
            if len(set(anchors)) != 3 or not set(anchors) <= known & set(faces[fi]):
                raise ValueError('Panel anchors are not three known face corners')
            lowered.append(dict(kind='panel',face=fi,anchors=list(anchors),source_step=ordinal))
            known.update(faces[fi])
        elif kind == 'sphere':
            v = step['vertex']; anchors = step['anchors']
            if v in known or len(set(anchors)) != 3 or not set(anchors) <= known:
                raise ValueError('Invalid sphere known/unknown labels')
            if any(tuple(sorted((v,a))) not in data['metric'] for a in anchors):
                raise ValueError('Sphere constraint is not prescribed by a face')
            proof = structural.sphere_certificate(v,anchors,data['face_sets'],data['metric'])
            if proof is None:
                raise ValueError('Sphere noncollinearity is not proved from input')
            lowered.append(dict(kind='sphere',vertex=v,anchors=list(anchors),
                                noncollinearity=proof[1],source_step=ordinal))
            known.add(v)
        elif kind == 'hinge':
            parent, child, v = step['parent'], step['child'], step['vertex']
            edge = tuple(sorted(step['edge']))
            if not any((p,c,e,w)==(parent,child,edge,v) for p,c,e,w,g in data['hinges']):
                raise ValueError('Hinge does not meet input-derived strict trivalent hypotheses')
            if not set(faces[parent]) <= known or not set(edge) <= known:
                raise ValueError('Hinge parent is not fixed')
            def other_neighbor(fi):
                face=faces[fi]; j=face.index(v)
                neighbors={face[j-1],face[(j+1)%len(face)]}-set(edge)
                if len(neighbors)!=1:
                    raise ValueError('Invalid trivalent face corner')
                return neighbors.pop()
            w, c = other_neighbor(parent), other_neighbor(child)
            a,b = edge
            if len({a,b,w,c}) != 4 or w not in known or c in known:
                raise ValueError('Hinge cannot lower to a new sphere vertex')
            if any(tuple(sorted((c,k))) not in data['metric'] for k in (a,b,w)):
                raise ValueError('Hinge sphere lacks a prescribed chord')
            third = [i for i,f in enumerate(faces) if i not in (parent,child) and {v,w,c}<=set(f)]
            if len(third)!=1:
                raise ValueError('Missing unique third trivalent face')
            proof=dict(rule='regular_face',face=parent,third_face=third[0],
                       source_hinge=dict(parent=parent,child=child,edge=list(edge),vertex=v))
            lowered.append(dict(kind='sphere',vertex=c,anchors=[a,b,w],
                                noncollinearity=proof,source_step=ordinal))
            known.add(c)
            if not set(faces[child]) <= known:
                lowered.append(dict(kind='panel',face=child,anchors=[a,b,c],source_step=ordinal))
                known.update(faces[child])
        else:
            raise ValueError('Unknown finite step: '+str(kind))
    return lowered, known


def lower(faces, safe_plan):
    """Validate and lower an existing safe closure plan without rediscovery."""
    if safe_plan.get('route') != 'one_parameter_closure_candidate':
        raise ValueError('A safe one-parameter closure candidate is required')
    data=structural.prepare(faces); seed=safe_plan['seed']; best=safe_plan['best']
    if seed.get('input_face_sha256',_face_digest(faces)) != _face_digest(faces):
        raise ValueError('Seed belongs to another input face list')
    base=seed['base_face']
    seed_steps, known=lower_steps(faces,seed['steps'],faces[base],data)
    if known != set(seed['reached']):
        raise ValueError('Seed reached labels disagree with validated construction')
    parameter=best['parameter']; edge=parameter['anchors']
    if len(set(edge))!=2 or not set(edge)<=known:
        raise ValueError('Parameter requires two distinct known labels')
    if parameter['kind']=='circle':
        v=parameter['vertex']
        if v in known or any(tuple(sorted((v,a))) not in data['metric'] for a in edge):
            raise ValueError('Circle is not prescribed by two distances')
        hinge=dict(kind='circle',vertex=v,edge=list(edge)); added={v}
    elif parameter['kind']=='hinged_face':
        fi=parameter['face']; face=faces[fi]; a,b=edge
        if set(face)&known != set(edge) or face[(face.index(a)+1)%len(face)]!=b:
            raise ValueError('Hinged face must share the directed edge with known region')
        hinge=dict(kind='hinge',face=fi,edge=list(edge)); added=set(face)-known
    else:
        raise ValueError('Unsupported parameter kind')
    if added != set(parameter['added']):
        raise ValueError('Parameter labels disagree with construction')
    steps,reached=lower_steps(faces,best['tail']['steps'],known|added,data)
    if reached!=set(best['tail']['reached']):
        raise ValueError('Tail reached labels disagree with validated construction')
    return dict(base=base,seed_vertices=sorted(known),seed_steps=seed_steps,hinge=hinge,
                steps=steps,reached=sorted(reached),input_face_sha256=_face_digest(faces),
                scope='Necessary parameter cover from checked finite rules; exact closures and singular reconstruction still required')


def seed_poses(faces, safe_plan, deadline=float('inf'), checkpoint=None, on_checkpoint=lambda s:None):
    """Enumerate every finite seed branch, with an explicit resumable frontier.

    No branch-count cap and no reflection quotient. Deadline checks occur between
    exact operations; callers need a process watchdog to bound a native operation.
    Unresolved tasks stay in the frontier and are never counted as exclusions.
    """
    import runtime
    seed=safe_plan['seed']; lower(faces,safe_plan)  # Recheck the stored hypotheses.
    binding=_face_digest(faces)
    # Timings and ranking diagnostics are not part of a construction identity.
    seed_definition={key:seed[key] for key in ('base_face','steps','reached')}
    if checkpoint:
        if (checkpoint.get('schema')!='safe-finite-seeds-v1'
                or checkpoint['input_face_sha256']!=binding or checkpoint['seed']!=seed_definition):
            raise ValueError('Seed checkpoint input or plan mismatch')
        stack=list(checkpoint['stack']); complete=list(checkpoint['complete']); excluded=checkpoint['excluded']
    else:
        try:
            initial=runtime.initial(faces,seed['base_face'])
        except runtime.Excluded:
            return [],dict(complete=True,finite_seed_count=0,excluded=1,unresolved=[],checkpoint=None)
        stack=[dict(stage=0,points=runtime.pack(initial),word=[])]; complete=[]; excluded=0
    def state():
        return dict(schema='safe-finite-seeds-v1',input_face_sha256=binding,seed=seed_definition,
                    stack=stack,complete=complete,excluded=excluded)
    on_checkpoint(state()); reason=None
    while stack and monotonic()<deadline:
        task=stack[-1]; points=runtime.unpack(task['points']); stage=task['stage']
        if stage==len(seed['steps']):
            complete.append(task); stack.pop(); on_checkpoint(state()); continue
        try:
            children=runtime.children(faces,points,seed['steps'][stage])
        except runtime.Excluded:
            children=[]
        except runtime.Unresolved as error:
            reason=str(error); break
        stack.pop()
        if not children: excluded+=1
        for ordinal,child in reversed(list(enumerate(children))):
            stack.append(dict(stage=stage+1,points=runtime.pack(child),word=task['word']+[ordinal]))
        on_checkpoint(state())
    rows=[(runtime.unpack(task['points']),task['word']) for task in complete]
    return rows,dict(complete=not stack,finite_seed_count=len(rows),excluded=excluded,
                     unresolved=[] if not stack else [reason or 'seed allowance exhausted'],
                     checkpoint=state() if stack else None)
