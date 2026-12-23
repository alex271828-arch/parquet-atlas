"""Input-only local-prefix covers with a checked finite remainder.

Ranks are incidence estimates, never dimension, finiteness or exclusion claims.
No coefficient field, polynomial system, realization or Cartesian search here.
"""
from copy import deepcopy
from hashlib import sha256
from itertools import combinations
import json
import closure_planning
import multi_planning
import structural
import symbolic_plan


def digest(value):return sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def _semantic(value):
    if isinstance(value,dict):return {k:_semantic(v)for k,v in value.items()if k!='seconds'}
    if isinstance(value,(list,tuple)):return [_semantic(v)for v in value]
    return value


def _seed(faces,base,data):
    known=set(faces[base]);allv=set(data['vertices'])
    return dict(base_face=base,steps=[],reached=sorted(known),complete=known==allv,
                unresolved_vertices=sorted(allv-known),binary_steps=0,
                input_face_sha256=digest(faces))


def _parameter(faces,parameter,known,data):
    anchors=parameter['anchors']
    if len(anchors)!=2 or len(set(anchors))!=2 or not set(anchors)<=known:
        raise ValueError('Parameter requires two distinct known anchors')
    if parameter['kind']=='circle':
        vertex=parameter['vertex'];added={vertex}
        if vertex in known or vertex not in data['vertices']:raise ValueError('Circle target must be a new input vertex')
    elif parameter['kind']=='hinged_face':
        fi=parameter['face']
        if type(fi)is not int or not 0<=fi<len(faces):raise ValueError('Invalid hinged face')
        face=faces[fi];a,b=anchors
        if set(face)&known!=set(anchors)or face[(face.index(a)+1)%len(face)]!=b:
            raise ValueError('Hinged face requires exactly its known directed edge')
        vertex=face[(face.index(b)+1)%len(face)];added=set(face)-known
    else:raise ValueError('Unsupported implicit parameter kind')
    if len(parameter['added'])!=len(set(parameter['added']))or set(parameter['added'])!=added:
        raise ValueError('Parameter label coverage mismatch')
    if any(tuple(sorted((vertex,a)))not in data['metric']for a in anchors):
        raise ValueError('Circle lacks two original input distances')
    return added,vertex


def _validated(faces,plan,cut):
    data=structural.prepare(faces);allv=set(data['vertices']);seed=plan['seed'];base=seed['base_face']
    if type(base)is not int or not 0<=base<len(faces):raise ValueError('Invalid canonical base face')
    if seed['steps']:raise ValueError('Nonempty finite seed needs a complete separate sign cover')
    known=set(faces[base]);fixed=set(known)
    if len(seed['reached'])!=len(known)or set(seed['reached'])!=known:raise ValueError('Base-only seed label mismatch')
    if seed.get('input_face_sha256',digest(faces))!=digest(faces):raise ValueError('Seed belongs to different input faces')
    segments=plan['segments']
    if not segments or plan.get('parameter_count',len(segments))!=len(segments):raise ValueError('Nonempty complete parameter sequence required')
    if (set(cut)!={'segment_index','stage'}or type(cut['segment_index'])is not int
        or cut['segment_index']!=len(segments)-1 or type(cut['stage'])is not int):
        raise ValueError('Local cut must follow the final parameter')
    final_steps=segments[-1]['tail']['steps']
    if not 0<=cut['stage']<=len(final_steps):raise ValueError('Invalid final-segment cut stage')
    coordinates=quadrics=fixed_circles=unused_before=0;cut_known=None;remaining=None;recomputed=[]
    for index,segment in enumerate(segments):
        before=set(known);parameter=segment['parameter'];added,vertex=_parameter(faces,parameter,known,data)
        is_fixed=set(parameter['anchors'])<=fixed
        coordinates+=2 if is_fixed else 3;quadrics+=1 if is_fixed else 2;fixed_circles+=int(is_fixed)
        known|=added;steps=segment['tail']['steps']
        available=closure_planning.closures(faces,data,dict(reached=sorted(before)),parameter,steps)
        if index==len(segments)-1:
            recomputed=available
            prefix=steps[:cut['stage']]
            lowered,cut_known=symbolic_plan.lower_steps(faces,prefix,known,data)
            coordinates+=3*sum(s['kind']=='sphere'for s in lowered)
            quadrics+=3*sum(s['kind']=='sphere'for s in lowered)
            remaining,reached=symbolic_plan.lower_steps(faces,steps[cut['stage']:],cut_known,data)
        else:
            unused_before+=sum(len(row['equations'])for row in available)
            lowered,reached=symbolic_plan.lower_steps(faces,steps,known,data)
            coordinates+=3*sum(s['kind']=='sphere'for s in lowered)
            quadrics+=3*sum(s['kind']=='sphere'for s in lowered)
        if set(segment['tail']['reached'])!=reached:raise ValueError('Finite segment reached-label mismatch')
        known=reached
    if known!=allv or plan.get('complete')is not True or set(plan['reached'])!=allv:
        raise ValueError('Remaining checked finite steps do not cover every input label')
    if plan.get('unresolved_vertices',[]):raise ValueError('Stored plan retains unresolved input labels')
    literal=sum(sum(a in cut_known and b in cut_known for a,b in combinations(face,2))for face in faces)
    pairs=sum(a in cut_known and b in cut_known for a,b in data['metric'])
    extra=sum(len(row['equations'])for row in recomputed if row['stage']<=cut['stage'])
    return dict(supported=True,plan=deepcopy(plan),cut=dict(cut),base_face=base,
        known_labels=sorted(cut_known),remaining_steps=remaining,input_face_sha256=digest(faces),
        seed_labels=sorted(fixed),reached_labels=sorted(known),
        incidence=dict(coordinate_estimate=coordinates,mandatory_quadric_estimate=quadrics,
            fixed_seed_circle_pivots=fixed_circles,known_original_pairs=pairs,
            literal_original_chord_rows=literal,final_segment_unused_chords=extra,
            accumulated_unused_chords=unused_before+extra,
            estimated_constraint_deficit=max(0,coordinates-quadrics-unused_before-extra)),
        scope='One canonical base seed; every parameter consumed; all finite remainder signs and singular/admissibility obligations remain. Incidence is not dimension.')


def validate(faces,plan,cut):
    """Recheck source-bound plan incidence, never trust saved closure hints."""
    try:return _semantic(_validated(faces,plan,cut))
    except (KeyError,TypeError,IndexError,ValueError)as error:
        return dict(supported=False,reason=str(error))


def select(faces,seed_plan=None):
    """Preserve all ranked final-parameter cuts; no algebraic coverage claim.

    An explicit seed_plan may be a base-only structural seed or a complete
    multi-parameter plan. A nonempty finite seed is never silently reduced.
    """
    data=structural.prepare(faces);allv=set(data['vertices']);plans=[];rejected=[]
    if seed_plan is not None and 'segments'in seed_plan:
        plans=[_semantic(deepcopy(seed_plan))]
    else:
        if seed_plan is not None:
            seeds=[_semantic(deepcopy(seed_plan))]
        else:
            seeds=[];seen=set()
            for base in sorted(range(len(faces)),key=lambda i:(-len(faces[i]),i)):
                key=frozenset(faces[base])
                if key in seen:continue
                seen.add(key);seeds.append(_seed(faces,base,data))
        for seed in seeds:
            base=seed.get('base_face')
            if (type(base)is not int or not 0<=base<len(faces)or seed.get('steps')!=[]
                or len(seed.get('reached',[]))!=len(faces[base])or set(seed.get('reached',[]))!=set(faces[base])):
                rejected.append(dict(base_face=base,reason='Only a checked base-only seed is supported'));continue
            if seed.get('input_face_sha256',digest(faces))!=digest(faces):
                rejected.append(dict(base_face=base,reason='Seed input mismatch'));continue
            canonical=_seed(faces,base,data)
            try:plans.append(_semantic(multi_planning.plan(faces,seed=canonical)))
            except (KeyError,TypeError,IndexError,ValueError)as error:rejected.append(dict(base_face=base,reason=str(error)))
    candidates=[]
    for plan in plans:
        try:
            final=len(plan['segments'])-1
            if final<0:raise ValueError('No parameter required; use the ordinary finite route')
            steps=plan['segments'][final]['tail']['steps']
            # Check the complete plan first; no saved closure metadata is trusted.
            whole=validate(faces,plan,dict(segment_index=final,stage=len(steps)))
            if not whole['supported']:raise ValueError(whole['reason'])
            # Every stage is a safe candidate. Retain stages with new unused
            # input chords, plus final-stage fallback; derive all hints anew.
            previous=-1
            for stage in range(len(steps)+1):
                context=validate(faces,plan,dict(segment_index=final,stage=stage))
                if not context['supported']:raise ValueError(context['reason'])
                extra=context['incidence']['final_segment_unused_chords']
                if extra>previous and extra>0 or stage==len(steps):
                    rank=[context['incidence']['estimated_constraint_deficit'],
                        context['incidence']['coordinate_estimate'],-extra,
                        -context['incidence']['literal_original_chord_rows'],len(context['remaining_steps']),
                        -len(context['seed_labels']),plan['seed']['base_face'],stage,digest(plan)]
                    candidates.append(dict(context,rank=rank,plan_sha256=digest(plan)))
                previous=extra
        except (KeyError,TypeError,IndexError,ValueError)as error:
            rejected.append(dict(base_face=plan.get('seed',{}).get('base_face'),reason=str(error)))
    candidates.sort(key=lambda row:row['rank'])
    if not candidates:return dict(supported=False,reason='No supported base-only local prefix with a complete finite remainder',candidates=[],rejected=rejected)
    return dict(candidates[0],candidates=candidates,rejected=rejected)
