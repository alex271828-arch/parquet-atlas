"""Finite covers of exact partial placements, never partial-body acceptance.

An external prefix is a fixed coordinate restriction whose remaining ORIGINAL
input constraints still apply. Promotion requires complete seed/root/sign
accounting, including exceptional roots and projective infinity. Unknown
families lacking fixed coordinates remain explicit open obligations.
"""
from hashlib import sha256
import json


def digest(value):return sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def face_digest(faces):return sha256(json.dumps(faces,separators=(',',':')).encode()).hexdigest()


def body_leaf_accounting(result):
    """Every full body has exactly one ID and an accepted source leaf.

    Several admissible/duplicate leaves may reference the same body. Empty
    banks with empty rows satisfy this association predicate; separate coverage
    rules decide whether an early exclusion has sufficient leaf evidence.
    """
    try:
        body_ids=[body.get('id')for body in result.get('bodies',[])]
        accepted_ids=[leaf.get('id')for leaf in result.get('rows',[])if leaf.get('status')in ('admissible','duplicate')]
        return (all(type(i)is int and i>0 for i in body_ids+accepted_ids)and
                len(body_ids)==len(set(body_ids))and set(body_ids)==set(accepted_ids))
    except (AttributeError,TypeError,ValueError):return False


def validate_points(faces,packed,required=None):
    import runtime
    import exact_extension
    labels=[v for v,q in packed];vertices=set().union(*map(set,faces))
    if not labels or len(labels)!=len(set(labels))or not set(labels)<=vertices:raise ValueError('Invalid supplied prefix labels')
    if any(len(q)!=3 for v,q in packed):raise ValueError('A prefix point must have three exact coordinates')
    points=runtime.unpack(packed)
    bad=exact_extension.check(points,exact_extension.requirements(faces))
    if bad is not None:raise ValueError('Supplied prefix violates original constraints: '+str(bad))
    if required is not None:
        anchor=runtime.unpack(required)
        if not set(anchor)<=set(points)or any(points[v]!=q for v,q in anchor.items()):raise ValueError('A prefix changed its supplied parent seed')
    return points


def extract(faces,state,parent,validate_exact=True,*,artifact_directory=None,caller_binding=None):
    """Account for trusted, source-bound solver output; no certificate replay.

    ``faces`` must use the engine's normalized labels/orientations. This API
    checks consistent accounting; it does not certify arbitrary supplied JSON.
    The outer executor supplies the input/source/parent checkpoint bindings.
    """
    if state.get('faces_sha256')!=face_digest(faces):raise ValueError('Prefix source belongs to another input')
    import precompile_cover
    precompile_cover.verify_all(faces,state,artifact_directory,caller_binding)
    prefixes=[];bodies=[];open_tasks=[];excluded=[]
    def pending(reason,**reference):open_tasks.append(dict(reason=reason,**reference))
    cover=state.get('seed_coverage',{});seeds=state.get('seeds',[]);branches=state.get('branches',[])
    count=cover.get('finite_seed_count')
    if cover.get('complete')is not True or cover.get('unresolved')or cover.get('checkpoint')or type(count)is not int or count<0 or count!=len(seeds)or count!=len(branches):
        pending('Initial seed cover incomplete or unassociated')
    if count==0 and cover.get('excluded',0)<1:pending('Empty seed bank lacks an exclusion')
    for bi,branch in enumerate(branches):
        reference=dict(branch=bi)
        if bi>=len(seeds):pending('Branch lacks an exact seed',**reference);continue
        if branch.get('seed_excluded'):
            if branch.get('empty_seed_isometry'):
                from seed_empty_reuse import validate
                if not validate(state,bi):
                    pending('Changed empty-seed isometry association',**reference);continue
            if branch.get('complete')and branch.get('exclusion_reason')and not branch.get('rows'):excluded.append(dict(reference,seed=True,reason=branch['exclusion_reason']))
            else:pending('Unjustified excluded seed',**reference)
            continue
        elimination=branch.get('elimination',{});root_cover=branch.get('root_cover',{});degree=elimination.get('degree')
        if elimination.get('status')!='finite-cover'or type(degree)is not int or degree<0 or elimination.get('infinity_required')is not True or root_cover.get('degree')!=degree or root_cover.get('complex_root_count')!=degree:
            pending('No complete finite local parameter cover',**reference);continue
        roots=root_cover.get('parameters',[]);rows=branch.get('rows',[])
        if not roots or not roots[-1].get('infinity')or len(rows)!=len(roots)or branch.get('interval_checkpoint'):
            pending('Missing root/infinity rows or unfinished interval task',**reference);continue
        for ri,(root,row)in enumerate(zip(roots,rows)):
            ref=dict(branch=bi,root_row=ri)
            if row.get('parameter')!=root:raise ValueError('Root-row association changed')
            if row.get('interval',{}).get('excluded')is True:
                if row.get('complete')is not True or row.get('excluded')is not True:pending('Uncommitted interval exclusion',**ref)
                else:excluded.append(dict(ref,interval=True))
                continue
            expected=[];factor_missing=False;associated_factor=False
            if root.get('infinity'):expected=[None]
            else:
                factors=branch.get('factor_cover',[])
                if not factors or sum(f['degree']*f['multiplicity']for f in factors)!=degree:factor_missing=True
                for factor in factors:
                    relevant=any(ri in r['rows']for r in factor['potential_real'])
                    associated_factor|=relevant
                    if relevant and not factor.get('requires_exact'):factor_missing=True
                    if not factor.get('requires_exact'):continue
                    coverage=factor.get('exact_coverage',{});exact=factor.get('exact_roots',[])
                    if factor.get('exact_complete')is not True or coverage.get('degree')!=factor['degree']or coverage.get('complex_roots')!=factor['degree']or coverage.get('real_roots')!=len(exact):factor_missing=True
                    for record in exact:
                        associations=record.get('rows')
                        if (not isinstance(associations,list)or not associations or
                            any(type(j)is not int or not 0<=j<len(roots)or roots[j].get('infinity')for j in associations)):
                            factor_missing=True;continue
                        if ri in associations and record['value']not in expected:expected.append(record['value'])
            results=row.get('exact_results',[])
            # A retained complex ball can meet the real axis yet contain no
            # real root. Only complete exact coverage of its associated factors
            # justifies this empty row; an unassociated row stays OPEN.
            if (not root.get('infinity') and associated_factor and not factor_missing and not expected
                and row.get('complete')is True and row.get('excluded')is True
                and row.get('exact_values')==[] and row.get('exact_results')==[]
                and not row.get('exact_checkpoint')):
                excluded.append(dict(ref,exact_root_empty=True));continue
            if factor_missing or not expected or row.get('exact_values')!=expected or len(results)!=len(expected)or row.get('exact_checkpoint'):
                pending('Missing exact roots, associations, or reconstruction tasks',**ref);continue
            for vi,result in enumerate(results):
                value_ref=dict(ref,exact_value=vi,parameter_exact=expected[vi])
                if result.get('checkpoint'):
                    pending('Finite extension frontier is unfinished',**value_ref);continue
                if result.get('complete')is not True and result.get('terminal_open')is not True:
                    pending('Exact extension has no terminal coverage record',**value_ref);continue
                result_rows=result.get('rows',[])
                if not result_rows:pending('Exact extension has no leaf accounting',**value_ref);continue
                result_bodies=result.get('bodies',[])
                if not body_leaf_accounting(result):
                    pending('Full-body bank and accepted leaves are not exactly associated',**value_ref);continue
                for body in result_bodies:bodies.append(dict(origin=value_ref,body=body))
                for li,leaf in enumerate(result_rows):
                    origin=dict(value_ref,extension_row=li);status=leaf.get('status')
                    if status=='excluded':excluded.append(dict(origin,exact=True));continue
                    if status in ('admissible','duplicate'):
                        if not any(b.get('id')==leaf.get('id')for b in result.get('bodies',[])):pending('Accepted row lacks its complete body',**origin)
                        continue
                    if status!='open'or not leaf.get('points'):
                        pending('Unresolved leaf has no explicit exact partial placement',**origin);continue
                    if validate_exact:points=validate_points(faces,leaf['points'],seeds[bi]['points'])
                    else:
                        # Completion checks use source-bound, already validated
                        # coordinates. Repeat only data/association checks, never
                        # exact algebraic parsing or prescribed-chord geometry.
                        points={v:q for v,q in leaf['points']}
                        if len(points)!=len(leaf['points'])or not points or not set(points)<=set().union(*map(set,faces)):
                            raise ValueError('Invalid committed prefix labels')
                        if any(type(v)is not int or len(q)!=3 or any(not isinstance(x,str)for x in q)for v,q in points.items()):
                            raise ValueError('Invalid committed exact coordinate encoding')
                        if any(v not in points or points[v]!=q for v,q in seeds[bi]['points']):
                            raise ValueError('Committed prefix changed its supplied parent coordinates')
                    packed=sorted(leaf['points'],key=lambda r:r[0])
                    prefixes.append(dict(kind='exact_partial_placement',points=packed,known=sorted(points),
                                         prefix_sha256=digest(packed),origin=origin,word=leaf.get('word',[]),
                                         unresolved_reason=leaf.get('reason'),singular_obligations=leaf.get('singular',[]),
                                         admissible_body=False))
    return dict(schema='exact-prefix-cover-v1',faces_sha256=face_digest(faces),parent=parent,
                cover_complete=not open_tasks,prefixes=prefixes,bodies=bodies,excluded=excluded,open=open_tasks,
                realization_enumeration_complete=not open_tasks and not prefixes,
                scope='Fixed-prefix cover under every remaining original constraint; prefixes are not admissible bodies')


def candidates(faces,known,base):
    import structural,closure_planning,algebra_planning
    data=structural.prepare(faces);known=set(known)
    if not set(faces[base])<=known:raise ValueError('Supplied prefix lacks its fixed base face')
    seed=dict(base_face=base,steps=[],reached=sorted(known),complete=False,unresolved_vertices=sorted(set(data['vertices'])-known),
              binary_steps=0,extension_bound=None,input_face_sha256=face_digest(faces),algebraic_seed_cost=[0,0,0,len(faces[base]),base],external_exact_prefix=True)
    saturation=set(structural.from_base(faces,base,data,initial_known=known)['reached']);out=[]
    for parameter in closure_planning.candidates(faces,seed,data):
        tail=structural.from_base(faces,base,data,initial_known=known|set(parameter['added']))
        equations=closure_planning.closures(faces,data,seed,parameter,tail['steps'])
        ranking=algebra_planning.rank_candidate(faces,data,seed,parameter,tail,equations,saturation)
        if ranking['first_local']is None and ranking['first_direct']is None:continue
        out.append(dict(route='external_prefix_closure_candidate',seed=seed,best=dict(parameter=parameter,tail=tail,closures=equations),ranking=ranking))
    out.sort(key=lambda p:p['ranking']['cost']);return out


def lower(faces,prefix,candidate):
    import structural,symbolic_plan
    if prefix.get('prefix_sha256')!=digest(prefix['points']):raise ValueError('Supplied prefix coordinate hash changed')
    points=validate_points(faces,prefix['points']);known=set(points);seed=candidate['seed'];best=candidate['best'];parameter=best['parameter']
    if set(seed['reached'])!=known or seed['input_face_sha256']!=face_digest(faces):raise ValueError('Next plan does not match the supplied prefix')
    anchors=parameter['anchors'];a,b=anchors;data=structural.prepare(faces)
    if a==b or not {a,b}<=known:raise ValueError('Next circle needs distinct known anchors')
    if points[a]==points[b]:raise ValueError('Coincident supplied circle anchors')
    if parameter['kind']=='circle':
        v=parameter['vertex'];added={v}
        if v in known or any(tuple(sorted((v,k)))not in data['metric']for k in anchors):raise ValueError('Invalid next circle')
        hinge=dict(kind='circle',vertex=v,edge=list(anchors))
    elif parameter['kind']=='hinged_face':
        face=faces[parameter['face']];added=set(face)-known
        if set(face)&known!={a,b}or face[(face.index(a)+1)%len(face)]!=b:raise ValueError('Invalid next hinged panel')
        hinge=dict(kind='hinge',face=parameter['face'],edge=list(anchors))
    else:raise ValueError('Unsupported next parameter')
    if not added or added!=set(parameter['added']):raise ValueError('Next closure does not add labels')
    steps,reached=symbolic_plan.lower_steps(faces,best['tail']['steps'],known|added,data)
    if reached!=set(best['tail']['reached']):raise ValueError('Next tail coverage changed')
    return dict(base=seed['base_face'],seed_vertices=sorted(known),seed_steps=[],hinge=hinge,steps=steps,reached=sorted(reached),
                input_face_sha256=face_digest(faces),external_prefix_sha256=prefix['prefix_sha256'],
                scope='Conditional cover from the supplied exact prefix; never regenerate the base-face seed')


def initial_job(faces,prefix,candidate,parent_binding):
    if parent_binding.get('cover_complete')is not True:raise ValueError('Cannot promote an incomplete exact-prefix cover')
    plan=lower(faces,prefix,candidate)
    return dict(schema='pde-parameter-state-v1',faces_sha256=face_digest(faces),safe_plan=candidate,plan=plan,
                seeds=[dict(points=prefix['points'],word=prefix['word'])],branches=[dict(rows=[],complete=False)],
                seed_coverage=dict(complete=True,finite_seed_count=1,excluded=0,unresolved=[],checkpoint=None,
                                   kind='external_exact_prefix',parent=parent_binding,prefix_sha256=prefix['prefix_sha256']),
                seconds=0,complete=False,external_prefix=True)
