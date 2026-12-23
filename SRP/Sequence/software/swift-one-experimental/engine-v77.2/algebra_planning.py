"""Rank safe circle covers by cheap, input-derived algebraic closure hints.

Every offered seed is a prefix of a checked finite construction. Every offered
parameter covers all seed extensions. Hints affect order only: they establish
neither a nonzero eliminant nor finite roots. All alternatives are retained by
default, including partial tails for necessary local absence reductions.
"""
from hashlib import sha256
from itertools import combinations
from copy import deepcopy
import json
from time import monotonic
import closure_planning
import structural


def _pair(a,b):return tuple(sorted((a,b)))


def local_hint(faces,known,metric,seed):
    """Cheap incidence analogue of local_closure's sphere/affine candidates."""
    known=set(known);vertices=set().union(*map(set,faces));unknown=vertices-known
    direct={v:{a for a in known if _pair(v,a)in metric}for v in unknown}
    anchors={v:set(direct[v])for v in unknown}
    # In a regular face, any two fixed corners and a target corner determine
    # the others affinely. External distances can therefore transfer to target.
    for face in faces:
        fixed=set(face)&known;missing=set(face)-known
        if len(fixed)<2:continue
        for v in missing:
            anchors[v].update(c for y in missing-{v}for c in known if _pair(y,c)in metric)
    candidates=[]
    for v in sorted(anchors):
        if len(anchors[v])>=4:
            derived=len(anchors[v]-direct[v])
            candidates.append(((0,derived,-len(anchors[v]&seed),v),dict(kind='one',vertices=[v],anchors=sorted(anchors[v]),derived_count=derived)))
    for v,w in combinations(sorted(anchors),2):
        if _pair(v,w)not in metric:continue
        if any(v in face and w in face and len(set(face)&known)>=2 for face in faces):continue
        common=anchors[v]&anchors[w]
        if not common:continue
        finite=len(anchors[v])>=3 and len(anchors[w])>=3
        virtual=False
        if not finite:
            for q,r in ((v,w),(w,v)):
                if len(anchors[q])<3 or len(anchors[r])<2:continue
                virtual=any(q in face and len(set(face)&known&anchors[q])>=2 and any(y not in known and y not in(q,r)and _pair(r,y)in metric for y in face)for face in faces)
                if virtual:break
        if finite or virtual:
            derived=len(anchors[v]-direct[v])+len(anchors[w]-direct[w])+int(virtual)
            candidates.append(((1,derived,-len((anchors[v]|anchors[w])&seed),v,w),dict(kind='pair',vertices=[v,w],anchors=[sorted(anchors[v]),sorted(anchors[w])],derived_count=derived,virtual=virtual)))
    return min(candidates,key=lambda x:x[0])[1] if candidates else None


def rational_witness(parameter,known,metric):
    if parameter['kind']!='circle':return None
    v=parameter['vertex'];a,b=parameter['anchors']
    for w in sorted(set(known)-{a,b}):
        if all(_pair(w,k)in metric and metric[_pair(w,k)]==metric[_pair(v,k)] for k in(a,b)):return w
    return None


def seed_prefixes(faces,data):
    """Deduplicate reached sets, preserving the least costly safe seed."""
    chosen={}
    for base in range(len(faces)):
        full=structural.from_base(faces,base,data);known=set(faces[base]);steps=[];binary=0
        for next_step in [None,*full['steps']]:
            if next_step is not None:
                steps.append(next_step)
                if next_step['kind']=='sphere':known.add(next_step['vertex']);binary+=1
                else:
                    known.update(faces[next_step.get('child',next_step.get('face'))])
                    binary+=int(next_step['kind']=='hinge')
            # Base triangles and squares have rational scaled coordinates;
            # pentagons and larger panels can enlarge the constant number field.
            sizes={len(faces[base])}|{len(faces[s.get('child',s.get('face'))])for s in steps if s['kind']!='sphere'}
            field_hint=sum(n for n in sizes if n not in(3,4,6))
            cost=(binary,field_hint,len(steps),len(faces[base]),base)
            key=tuple(sorted(known))
            seed=dict(base_face=base,steps=list(steps),reached=list(key),complete=len(known)==len(data['vertices']),
                      unresolved_vertices=sorted(set(data['vertices'])-known),binary_steps=binary,
                      extension_bound=2**binary if len(known)==len(data['vertices'])else None,
                      input_face_sha256=sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest(),
                      algebraic_seed_cost=list(cost))
            if key not in chosen or cost<chosen[key][0]:chosen[key]=(cost,seed)
    return [seed for _,seed in sorted(chosen.values(),key=lambda x:x[0])]


def rank_candidate(faces,data,seed,parameter,tail,equations,finite_saturation,*,hint_lookup=None):
    known=set(seed['reached'])|set(parameter['added']);seedset=set(seed['reached']);radicals=0;local=[]
    direct_stages={entry['stage']for entry in equations};first_direct=None
    for stage,step in enumerate([None,*tail['steps']]):
        if step is not None:
            if step['kind']=='sphere':known.add(step['vertex']);radicals+=1
            else:
                known.update(faces[step.get('child',step.get('face'))]);radicals+=int(step['kind']=='hinge')
        hint=local_hint(faces,known,data['metric'],seedset)if hint_lookup is None else hint_lookup(known,seedset)
        if hint is not None:local.append(dict(stage=stage,radicals=radicals,**hint))
        if stage in direct_stages and first_direct is None:first_direct=dict(stage=stage,radicals=radicals)
    first_local=min(local,key=lambda h:(h['radicals'],h['stage'],h['kind']!='one',h['derived_count']))if local else None
    first=min([h for h in (first_local,first_direct)if h is not None],key=lambda h:(h['radicals'],h['stage']))if first_local or first_direct else None
    witness=rational_witness(parameter,seedset,data['metric'])
    already_finite=set(parameter['added'])<=finite_saturation
    cost=(already_finite,first['radicals']if first else 10**6,not bool(witness is not None),
          seed['algebraic_seed_cost'][0],seed['algebraic_seed_cost'][1],
          first['stage']if first else 10**6,
          first_local['derived_count']if first_local else 10**6,
          not tail['complete'],len(tail['unresolved_vertices']),tail['binary_steps'],
          seed['base_face'],str(parameter))
    return dict(cost=list(cost),first_local=first_local,first_direct=first_direct,
                rational_circle_witness=witness,parameter_already_finite=already_finite,local_hints=local)


def discover(faces):
    start=monotonic();data=structural.prepare(faces);seeds=seed_prefixes(faces,data);plans=[];count=0
    hint_cache={}
    def cached_hint(known,seed):
        # Faces and metric are fixed for this discovery; stage/radicals are not cached.
        key=(frozenset(known),frozenset(seed))
        if key not in hint_cache:hint_cache[key]=local_hint(faces,known,data['metric'],seed)
        return deepcopy(hint_cache[key])
    for seed in seeds:
        if seed['complete']:continue
        finite_saturation=set(structural.from_base(faces,seed['base_face'],data,initial_known=seed['reached'])['reached'])
        for parameter in closure_planning.candidates(faces,seed,data):
            count+=1
            tail=structural.from_base(faces,seed['base_face'],data,initial_known=set(seed['reached'])|set(parameter['added']))
            equations=closure_planning.closures(faces,data,seed,parameter,tail['steps'])
            ranking=rank_candidate(faces,data,seed,parameter,tail,equations,finite_saturation,hint_lookup=cached_hint)
            if ranking['first_local']is None and ranking['first_direct']is None:continue
            plans.append(dict(route='one_parameter_closure_candidate',seed=seed,
                              best=dict(parameter=parameter,tail=tail,closures=equations),ranking=ranking,
                              scope='Input-derived necessary cover. Local closure hints rank only; singular fibers and complete reconstruction remain mandatory.'))
    plans.sort(key=lambda p:p['ranking']['cost'])
    return dict(plans=plans,seed_count=len(seeds),candidate_count=count,retained_count=len(plans),
                seconds=monotonic()-start,truncated=False,
                scope='All ranked candidates retained. Each independently covers the input; opening one does not establish absence or finite roots.')
