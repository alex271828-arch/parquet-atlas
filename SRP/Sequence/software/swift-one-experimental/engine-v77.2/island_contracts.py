"""Cheap accounting of a recursive exact-prefix tree; no solver replay.

The source-bound local algorithms supply mathematical coverage and admissibility.
This checks that their committed root/sign leaves are associated with every
outer task and full classified body, without recomputing a closure or root.
"""
from hashlib import sha256
import json
from pathlib import Path
import prefix_cover


def binding(faces,parent_state_path,caller_binding):
    return dict(faces_sha256=prefix_cover.face_digest(faces),
                parent_state_sha256=sha256(Path(parent_state_path).read_bytes()).hexdigest(),caller=caller_binding)


def report(state,out,expected_binding):
    try:
        out=Path(out);faces=state['faces']
        if state['binding']!=expected_binding:raise ValueError('Island input/source/runtime binding changed')
        if state.get('complete')is not True or state['frontier']or state['open']:raise ValueError('Island frontier or open obligations remain')
        raw=(out/'parent-state.json').read_bytes()
        if sha256(raw).hexdigest()!=expected_binding['parent_state_sha256']:raise ValueError('Initial parameter checkpoint hash changed')
        if prefix_cover.face_digest(faces)!=expected_binding['faces_sha256']:raise ValueError('Island face-list identity changed')
        bodies=[];queue=[];seen=set();jobs=[]
        def read_cover(reference,source_path,artifact_directory=None):
            relative=Path(reference['path'])
            if relative.is_absolute()or '..'in relative.parts:raise ValueError('Nonlocal island cover reference')
            blob=(out/relative).read_bytes();cover=json.loads(blob)
            if reference.get('cover_complete')is not True or sha256(blob).hexdigest()!=reference['sha256']:
                raise ValueError('Uncommitted or changed prefix cover')
            current=source_path.read_bytes()
            if sha256(current).hexdigest()!=cover['parent']['sha256']:raise ValueError('Prefix cover changed its parameter-state association')
            parameter=json.loads(current)
            from factor_root_cover import verify_artifact
            for branch in parameter['branches']:
                root_cover=branch.get('root_cover',{})
                if any(key in root_cover for key in ('factor_isolation_sha256','factor_isolation_artifact','factor_records')):
                    verify_artifact(source_path.parent if artifact_directory is None else artifact_directory,root_cover)
            rebuilt=prefix_cover.extract(faces,parameter,cover['parent'],validate_exact=False,
                artifact_directory=source_path.parent if artifact_directory is None else artifact_directory,caller_binding=expected_binding['caller'])
            if prefix_cover.digest(rebuilt)!=prefix_cover.digest(cover)or cover.get('cover_complete')is not True:
                raise ValueError('Prefix cover has missing root/sign accounting')
            bodies.extend(row['body']for row in cover['bodies'])
            return cover
        root=read_cover(state['root_cover'],out/'parent-state.json',artifact_directory=out.parent)
        root_prefixes={prefix_cover.digest(dict(root=i,prefix=p['prefix_sha256'])):p for i,p in enumerate(root['prefixes'])}
        for index,prefix in enumerate(root['prefixes']):
            queue.append((prefix_cover.digest(dict(root=index,prefix=prefix['prefix_sha256'])),prefix,state['root_cover']))
        while queue:
            key,prefix,parent=queue.pop()
            if key in seen:raise ValueError('Repeated island task identity')
            seen.add(key);job=state['jobs'][key]
            if not isinstance(job,dict):raise ValueError('Invalid island task record')
            if job.get('status')=='excluded_by_empty_prefix':
                if job.get('children')!=[]or job.get('open')!=0:raise ValueError('Reused absence has unresolved children')
                from island_empty_reuse import validate
                source=validate(state,out,root_prefixes,key,prefix,parent,job['proof'])
                jobs.append(dict(id=key,children=0,excluded_by_empty_prefix=source,bodies=0));continue
            if job.get('status')not in ('expanded','decided')or job.get('open')!=0:raise ValueError('Island task is not completely covered')
            path=Path(job['cover']['path']);expected_parent=Path('jobs')/key
            if path.parent.parent!=expected_parent or path.name!='prefix-cover.json'or not path.parent.name.startswith('attempt-'):
                raise ValueError('Conditional cover belongs to another island task')
            attempt=int(path.parent.name[len('attempt-'):]);source_path=out/path.parent/'state.json'
            current=json.loads(source_path.read_text())
            if (len(current['seeds'])!=1 or current['seeds'][0]['points']!=prefix['points']or
                current['seed_coverage'].get('parent')!=parent or current['plan'].get('external_prefix_sha256')!=prefix['prefix_sha256']or
                current['seed_coverage'].get('kind')!='external_exact_prefix'or current['seed_coverage'].get('prefix_sha256')!=prefix['prefix_sha256']):
                raise ValueError('Conditional attempt lost its supplied exact prefix')
            cover=read_cover(job['cover'],source_path);children=[]
            for index,child in enumerate(cover['prefixes']):
                if not set(prefix['known'])<set(child['known']):raise ValueError('Island child has no strict known-label growth')
                child_id=prefix_cover.digest(dict(parent=key,attempt=attempt,child=index,prefix=child['prefix_sha256']))
                children.append(child_id);queue.append((child_id,child,job['cover']))
            if children!=job['children']:raise ValueError('Conditional cover lost or added a child task')
            jobs.append(dict(id=key,attempt=attempt,children=len(children),excluded=len(cover['excluded']),bodies=len(cover['bodies'])))
        if seen!=set(state['jobs']):raise ValueError('Orphan island job lacks a root-cover association')
        by_metric={}
        for body in bodies:by_metric.setdefault(tuple(body['squared_distances_exact']),[]).append(body)
        bank=state['bank'];actual=[tuple(body['squared_distances_exact'])for body in bank]
        if len(actual)!=len(set(actual))or set(actual)!=set(by_metric):raise ValueError('Complete body bank is missing or duplicates source bodies')
        for body in bank:
            payload={k:v for k,v in body.items()if k!='id'}
            if not any(payload=={k:v for k,v in original.items()if k!='id'}for original in by_metric[tuple(body['squared_distances_exact'])]):
                raise ValueError('Published bank body changed its classified source payload')
        return dict(complete=True,parent_prefix_count=len(root['prefixes']),parent_excluded_leaves=len(root['excluded']),
                    conditional_jobs=jobs,labeled_metric_count=len(bank),open_tasks=0,
                    scope='Every exact-prefix task covered; complete labeled body bank. Public equivalence remains the caller obligation.')
    except (KeyError,TypeError,ValueError,OSError,IndexError,AttributeError)as error:
        return dict(complete=False,reason=str(error))


def complete(state,out,expected_binding):return report(state,out,expected_binding)['complete']
