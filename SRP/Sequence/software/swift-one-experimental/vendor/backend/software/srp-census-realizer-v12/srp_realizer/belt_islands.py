"""Experimental belt-guided discovery and exhaustive anchored-bank joining.

Belts rank exact construction choices. They never establish rigidity or
exclude a placement by themselves. All selected anchored banks must be
complete, and their full compatible Cartesian product is retained.
"""
from itertools import combinations
import time
import sympy as S

from .arithmetic import ExactArithmetic, Undecided, encode_scalar
from .circle_chain import coaxial_poses
from .circle_chain_algebra import certify_coaxial_only
from .circle_chain_patterns import detect
from .components import grow_bank
from .fm import belt_regions
from .growth import metric_facts
from .polynomial import gauge_polygon
from .result_contracts import require_complete
from .optional_work import DEFAULT_SECONDS
from .seeds import corona_patterns, corona_scalars, corona_coordinates
from .visibility import certify_embedding, compact


def _emit(progress,event,**payload):
    if progress is not None:progress(event,**payload)


def target_chords(points,faces,arithmetic):
    """Every prescribed chord whose endpoints have already been placed."""
    checked=0
    for (u,v),wanted in metric_facts(faces,range(len(faces))).items():
        if u not in points or v not in points:continue
        d=arithmetic.sub(points[u],points[v]);actual=arithmetic.dot(d,d)
        checked+=1
        if not arithmetic.equal(actual,wanted):
            return dict(status='excluded',reason='Exact prescribed chord mismatch',
                        vertices=[u,v],actual_squared=encode_scalar(actual),
                        required_squared=encode_scalar(wanted),checked=checked)
    return dict(status='certified',checked=checked)


def _embedded_bank(poses,faces,ids,a,exclusions):
    retained=[]
    for pose in poses:
        cert=certify_embedding(pose['points'],faces,ids,a)
        if cert['status']=='excluded':
            exclusions.append(dict(pose=pose['id'],stage='embedding',certificate=compact(cert)))
        elif cert['status']=='certified':
            retained.append(dict(pose,geometry=compact(cert)))
        else:
            raise Undecided('Belt/island placement embedding unresolved: '+str(cert.get('reason',cert['status'])))
    return retained


def discover_islands(faces,current,belt,a,progress=None,*,max_proposals=12,max_poses=64,max_islands=24,max_seconds=DEFAULT_SECONDS):
    """Prefer nontrivial exact seeds, then regular polygons beyond the belt.

    Different islands may share labels: their coordinates are independent
    intrinsic frames until a separate anchored closure places them. The
    proposal list is a strategy, not an assertion that no other seed exists.
    """
    outside=set(range(len(faces)))-set(belt)
    deadline=time.monotonic()+max(0.,float(max_seconds))
    if len(faces)>256 or max_proposals<1 or max_poses<1 or max_islands<1:
        return dict(status='finite',complete=True,components=[],trials=[],
                    selection_limited=True,reason='Optional island discovery preflight allowance')
    proposals=[]
    for pattern in corona_patterns(faces):
        ids=set(pattern['face_indices'])
        if ids & outside:
            proposals.append(('corona',pattern))
    polygons=sorted(outside,key=lambda i:(-len(faces[i]),i))
    # Larger single faces give equally complete intrinsic banks with greater
    # potential coverage. Triangles remain the fallback when no larger face
    # is available, rather than becoming extra rigid bodies unnecessarily.
    large=[i for i in polygons if len(faces[i])>3]
    proposals.extend(('face',i) for i in (large or polygons))
    islands=[];trials=[];seen=set()
    limited=False
    for trial_index,(kind,proposal) in enumerate(proposals):
        if trial_index>=max_proposals or len(islands)>=max_islands or time.monotonic()>=deadline:
            limited=True;break
        if kind=='corona':
            ids=list(proposal['face_indices'])
            seeds=[dict(id=p['id'],points=corona_coordinates(faces,proposal,p))
                   for p in corona_scalars(proposal['polygon_sizes'][2])]
        else:
            ids=[proposal];seeds=[dict(id='polygon',points=gauge_polygon(faces[proposal]))]
        if tuple(sorted(ids)) in seen:continue
        seen.add(tuple(sorted(ids)))
        if len(seeds)>max_poses:
            limited=True;continue
        bank=grow_bank(faces,ids,seeds,a,max_poses=max_poses,deadline=deadline,regional_growth=False)
        trial=dict(seed_kind=kind,seed_faces=ids,status=bank['status'],
                   saturated_faces=bank['face_indices'],poses=len(bank['poses']))
        trials.append(trial)
        _emit(progress,'belt island intrinsic bank',**trial)
        if bank['status']=='undecided':continue
        require_complete(bank,'Belt/island intrinsic bank',flag='exhaustive')
        if not bank['poses']:
            return dict(status='empty',complete=True,components=[],trials=trials,
                        proof=dict(seed_faces=ids,exhaustive_bank=bank))
        # Each intrinsic branch supplies a proposal region. The later joint
        # solver does not fix its intrinsic pose or omit other intrinsic shapes.
        for pose in bank['poses']:
            if len(islands)>=max_islands:
                limited=True;break
            grown=tuple(pose['face_indices'])
            if any(tuple(c['face_indices'])==grown for c in islands):continue
            island_belt=next(belt_regions(faces,grown),list(grown))
            islands.append(dict(seed_kind=kind,seed_faces=ids,face_indices=list(grown),
                                belt_faces=island_belt,intrinsic_pose_count=len(bank['poses'])))
    return dict(status='finite',complete=True,components=islands,trials=trials,selection_limited=limited)


def extend(points,faces,ids,arithmetic=None,progress=None,*,max_regions=4,max_bank_poses=64,max_join_states=256,max_join_attempts=512,audit=None):
    """Return a complete anchored finite extension, or leave the parent alone."""
    started=time.monotonic();a=arithmetic or ExactArithmetic()
    report=dict(method='Belt-guided island discovery and complete anchored Cartesian join',
                anchor_faces=list(ids),anchor_vertices=sorted(points),complete=False)
    # A belt is only a search region. Its flexibility is not a prerequisite
    # for an exhaustive anchored closure and must never be inferred from
    # overlapping belts or a constraint count.
    belt=next(belt_regions(faces,ids),list(ids))
    report['belt_face_indices']=belt
    report['belt_rigidity']='not assumed'
    _emit(progress,'belt island region search',faces=len(belt),anchor_faces=len(ids),anchor_vertices=len(points))
    # These are strategy limits. An oversized optional bank/join is discarded
    # atomically; no explored prefix can become a complete result.
    max_regions=4 if max_regions is None else max_regions
    if min(max_regions,max_bank_poses,max_join_states,max_join_attempts)<1:
        if audit:audit(dict(report,status='unsupported',reason='Optional island bank allowance'))
        return None
    patterns=detect(faces,points,a,require_followup=True)
    if not patterns:
        if audit:audit(dict(report,status='unsupported',reason='No supported anchored closure pattern'))
        return None
    discovered=discover_islands(faces,ids,belt,a,progress)
    report['islands']=discovered
    if discovered['status']=='empty':
        report.update(status='empty',complete=True,seconds=time.monotonic()-started)
        if audit:audit(report)
        return dict(status='finite',complete=True,class_excluded=True,poses=[],face_indices=list(ids),
                    proof=discovered['proof'],method=report['method'])
    candidates=[];seen=set()
    for pattern in patterns:
        for followup in pattern['followups']:
            required=set(pattern['face_indices'])|{followup['edge_triangle_face'],
                followup['consecutive_tip_triangle_face'],followup['target_face']}
            supporting=[]
            for island in discovered['components']:
                if not set(belt)&set(island['belt_faces']):continue
                union=set(belt)|set(island['belt_faces'])
                if required<=union and ({pattern['pentagon_face'],followup['target_face']}&set(island['face_indices'])):
                    supporting.append(island['seed_faces'])
            key=tuple(pattern['face_indices'])
            if not supporting or key in seen:continue
            seen.add(key)
            candidates.append(dict(pattern=pattern,followup=followup,islands=supporting))
    report['candidates']=[dict(face_indices=c['pattern']['face_indices'],new_vertices=c['pattern']['new_vertices'],
                              supporting_islands=c['islands'],followup_face=c['followup']['target_face']) for c in candidates]
    banks=[];covered=set(points);selected=[]
    while candidates and len(banks)<max_regions:
        candidates.sort(key=lambda c:(-len(set(c['pattern']['new_vertices'])-covered),
                                      len(c['pattern']['face_indices']),c['pattern']['face_indices']))
        candidate=candidates.pop(0);pattern=candidate['pattern'];followup=candidate['followup']
        if not set(pattern['new_vertices'])-covered:continue
        before=time.monotonic()
        _emit(progress,'belt island anchored closure start',faces=pattern['face_indices'],islands=candidate['islands'])
        reduction=certify_coaxial_only(pattern['step_cosine'],pattern['edge_apothem_squared'],
                                     next_chord_squared=followup['required_chord_squared'],
                                     closure_size=pattern.get('closure_size',5))
        if reduction['status']=='unsupported':continue
        if reduction['status'] not in ('coaxial_only','empty') or reduction.get('complete') is not True:
            raise Undecided('Island closure lacks a complete metric reduction')
        if reduction['status']=='empty':require_complete(reduction,'Empty island algebraic reduction')
        bank=(dict(status='empty',complete=True,poses=[]) if reduction['status']=='empty'
              else coaxial_poses(points,pattern,a))
        require_complete(bank,'Belt/island anchored regional bank')
        if len(bank['poses'])>max_bank_poses:continue
        face_ids=sorted(set(ids)|set(pattern['face_indices']));exclusions=[]
        poses=_embedded_bank(bank['poses'],faces,face_ids,a,exclusions)
        banks.append(dict(poses=poses,face_indices=face_ids))
        covered.update(pattern['new_vertices'])
        selected.append(dict(face_indices=face_ids,new_vertices=pattern['new_vertices'],islands=candidate['islands'],
                             metric_placements=len(bank['poses']),proper_placements=len(poses),exclusions=exclusions,
                             algebra_status=reduction['status'],algebra=reduction['proof'],seconds=time.monotonic()-before))
        _emit(progress,'belt island anchored closure complete',faces=len(face_ids),metric_placements=len(bank['poses']),
              proper_placements=len(poses),seconds=time.monotonic()-before)
        if not poses:break
    report['selected_regions']=selected
    if not banks:
        report.update(status='unsupported',reason='No complete anchored bank',seconds=time.monotonic()-started)
        if audit:audit(report)
        return None
    states=[dict(id='anchor',points=points)];union_ids=set(ids);join_notes=[];join_attempts=0
    for index,bank in enumerate(banks):
        product_size=len(states)*len(bank['poses'])
        if product_size>max_join_states or join_attempts+product_size>max_join_attempts:
            report.update(status='unsupported',reason='Optional Cartesian join preflight allowance',
                          estimated_next_product=product_size,seconds=time.monotonic()-started)
            if audit:audit(report)
            return None
        join_attempts+=product_size
        union_ids.update(bank['face_indices']);children=[]
        note=dict(region=index,input_placements=len(states),regional_placements=len(bank['poses']),exclusions=[])
        for state in states:
            for pose in bank['poses']:
                label=state['id']+'/'+pose['id'];q=dict(state['points'])
                shared=set(q)&set(pose['points'])
                mismatch=next((v for v in sorted(shared) if not all(a.equal(x,y)
                              for x,y in zip(q[v],pose['points'][v]))),None)
                if mismatch is not None:
                    note['exclusions'].append(dict(pose=label,reason='Exact shared-coordinate mismatch',vertex=mismatch));continue
                q.update(pose['points'])
                metric=target_chords(q,faces,a)
                if metric['status']=='excluded':
                    note['exclusions'].append(dict(pose=label,stage='target chords',certificate=metric));continue
                children.append(dict(id=label,points=q))
        states=_embedded_bank(children,faces,sorted(union_ids),a,note['exclusions'])
        note['surviving_placements']=len(states);join_notes.append(note)
        _emit(progress,'belt island banks joined',regions=index+1,faces=len(union_ids),
              vertices=len(states[0]['points']) if states else 0,placements=len(states))
    report.update(status='finite' if states else 'empty',complete=True,joins=join_notes,
                  face_indices=sorted(union_ids),surviving_placements=len(states),seconds=time.monotonic()-started)
    if audit:audit(report)
    return dict(status='finite',complete=True,poses=states,face_indices=sorted(union_ids),
                method=report['method'],proof=dict(complete_anchored_banks=len(banks),
                    joining='Entire compatible Cartesian product; exact shared coordinates, target chords and embedding',
                    scope='Anchored parent only; no heuristic exclusion'))
