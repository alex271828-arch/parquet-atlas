"""Absence-only congruence reuse between root prefixes of one bound tree.

Only directly decided empty root jobs supply a proof. Descendants, positive
jobs, unresolved jobs and reused exclusions never supply one. This deliberately
small scope avoids a second ancestry mechanism alongside island_contracts.
"""
from hashlib import sha256
import json
from pathlib import Path
import prefix_cover
import prefix_empty_reuse


def root_prefixes(state,out):
    out=Path(out);binding=state['binding'];faces=state['faces']
    raw=(out/'parent-state.json').read_bytes()
    if sha256(raw).hexdigest()!=binding['parent_state_sha256']or prefix_cover.face_digest(faces)!=binding['faces_sha256']:
        raise ValueError('Empty reuse lost the bound original input or parent')
    ref=state['root_cover']
    if ref.get('path')!='root-prefix-cover.json'or ref.get('cover_complete')is not True:
        raise ValueError('Empty reuse requires the committed root cover')
    blob=(out/ref['path']).read_bytes();cover=json.loads(blob)
    if sha256(blob).hexdigest()!=ref['sha256']or cover['parent']['sha256']!=sha256(raw).hexdigest():
        raise ValueError('Empty reuse root cover association changed')
    rebuilt=prefix_cover.extract(faces,json.loads(raw),cover['parent'],validate_exact=False,artifact_directory=out.parent,caller_binding=binding['caller'])
    if not cover['cover_complete']or prefix_cover.digest(rebuilt)!=prefix_cover.digest(cover):
        raise ValueError('Empty reuse root lacks complete local accounting')
    return {prefix_cover.digest(dict(root=i,prefix=p['prefix_sha256'])):p for i,p in enumerate(cover['prefixes'])}


def direct_source(state,out,key,prefix):
    """Validate data associations only; do not replay an exact search."""
    job=state['jobs'].get(key)
    if not isinstance(job,dict)or job.get('status')!='decided'or job.get('children')or job.get('open')!=0:return None
    ref=job['cover'];relative=Path(ref['path'])
    if (relative.is_absolute()or '..'in relative.parts or relative.parent.parent!=Path('jobs')/key
            or relative.name!='prefix-cover.json'or not relative.parent.name.startswith('attempt-')):
        raise ValueError('Empty source cover belongs to another task')
    int(relative.parent.name[len('attempt-'):])
    cover_raw=(Path(out)/relative).read_bytes()
    if ref.get('cover_complete')is not True or sha256(cover_raw).hexdigest()!=ref['sha256']:
        raise ValueError('Empty source cover bytes changed')
    cover=json.loads(cover_raw)
    if not isinstance(cover,dict):raise ValueError('Invalid empty source cover record')
    if cover.get('prefixes')or cover.get('bodies')or cover.get('open'):return None
    raw=(Path(out)/relative.parent/'state.json').read_bytes();current=json.loads(raw)
    if (ref.get('cover_complete')is not True or sha256(cover_raw).hexdigest()!=ref['sha256']
            or cover['parent']['sha256']!=sha256(raw).hexdigest()):raise ValueError('Empty source bytes changed')
    if (len(current['seeds'])!=1 or current['seeds'][0]['points']!=prefix['points']
            or current['seed_coverage'].get('parent')!=state['root_cover']
            or current['seed_coverage'].get('kind')!='external_exact_prefix'
            or current['seed_coverage'].get('prefix_sha256')!=prefix['prefix_sha256']
            or current['plan'].get('external_prefix_sha256')!=prefix['prefix_sha256']):
        raise ValueError('Empty source lost its root-prefix ancestry')
    rebuilt=prefix_cover.extract(state['faces'],current,cover['parent'],validate_exact=False,artifact_directory=Path(out)/relative.parent,caller_binding=state['binding']['caller'])
    if cover.get('cover_complete')is not True or prefix_cover.digest(rebuilt)!=prefix_cover.digest(cover):
        raise ValueError('Empty source lacks complete root/sign accounting')
    return dict(job=job,state_bytes=raw,cover_bytes=cover_raw,reference=dict(job=key,cover=ref),artifact_directory=Path(out)/relative.parent)


def records(state,out,roots,deadline):
    result=[]
    for key,prefix in roots.items():
        source=direct_source(state,out,key,prefix)
        if source is not None:
            try:
                record=prefix_empty_reuse.register_empty(state['faces'],prefix,source['job'],source['state_bytes'],
                    source['cover_bytes'],source['reference'],deadline,artifact_directory=source['artifact_directory'],caller_binding=state['binding']['caller'])
            except TimeoutError:break
            if record is not None:result.append(record)
    return result


def validate(state,out,roots,key,prefix,parent,proof):
    """Cheap source-bound proof accounting; exact distance calculation is trusted.

    Like a committed interval exclusion, the saved arithmetic verdict is not
    recomputed here. The normal algorithm binds its full distance vector to
    both immutable coordinate records before atomically removing the target.
    """
    if key not in roots or prefix!=roots[key]or parent!=state['root_cover']:
        raise ValueError('Reused absence is not a root-prefix task')
    source_key=proof['source_reference']['job']
    if source_key==key or source_key not in roots:raise ValueError('Absence source is not a different root task')
    source_prefix=roots[source_key];source=direct_source(state,out,source_key,source_prefix)
    if source is None:raise ValueError('Absence source is not directly proved empty')
    labels=prefix['known'];distances=proof['squared_distances_exact']
    expected=dict(vertex_order=labels,squared_distances_exact=distances)
    if (proof.get('excluded')is not True or proof.get('rule')!='empty_same_labeled_prefix_isometry'
            or proof['faces_sha256']!=prefix_cover.face_digest(state['faces'])
            or proof['target_prefix_sha256']!=prefix['prefix_sha256']
            or proof['source_prefix_sha256']!=source_prefix['prefix_sha256']
            or labels!=source_prefix['known']or proof['vertex_order']!=labels
            or not isinstance(distances,list)or any(not isinstance(x,str)for x in distances)
            or len(distances)!=len(labels)*(len(labels)-1)//2 or proof['squared_distance_count']!=len(distances)
            or proof['metric_sha256']!=prefix_cover.digest(expected)
            or proof['source_reference']!=source['reference']
            or proof['source_state_sha256']!=sha256(source['state_bytes']).hexdigest()
            or proof['source_cover_sha256']!=sha256(source['cover_bytes']).hexdigest()
            or proof.get('isometry_may_reverse_orientation')is not True):
        raise ValueError('Absence proof lost its metric or direct-source association')
    return source_key
