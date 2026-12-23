"""Absence-only transport between congruent labeled seeds of one input.

No search or root isolation is replayed. Exact pair distances establish an
ambient isometry, which may reverse orientation. Only a directly exhausted
empty branch can be a source; positive and unfinished branches remain intact.
"""
from hashlib import sha256
from itertools import combinations
import json
from time import monotonic


def digest(value):
    return sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def direct_empty(state,index):
    from contracts import parameter_complete
    try:
        branch=state['branches'][index]
        if branch.get('empty_seed_isometry'):
            return False
        if branch.get('seed_excluded'):
            # The normal caller verifies all source-bound cover artifacts
            # before asking for reuse. This is the cheap receipt predicate;
            # a capped, partial, or transported source is never admissible.
            from precompile_cover import SCHEMA
            ref=branch.get('interval_full_cover',{})
            coverage=ref.get('coverage',{})
            return (branch.get('exclusion_kind')=='interval_full_cover' and
                    branch.get('complete') is True and not branch.get('rows') and
                    ref.get('schema')==SCHEMA and ref.get('complete_exclusion') is True and
                    coverage.get('complete_exclusion') is True and
                    coverage.get('frontier')==0 and coverage.get('depth_pending')==0 and
                    coverage.get('excluded_chart_weight')=='2' and
                    coverage.get('total_chart_weight')=='2')
        view=dict(seed_coverage=dict(complete=True,finite_seed_count=1),
                  seeds=[state['seeds'][index]],branches=[branch])
        if not parameter_complete(view) or branch.get('interval_checkpoint'):
            return False
        return all(not row.get('exact_checkpoint') and
                   all(not result.get('bodies') for result in row.get('exact_results',[]))
                   for row in branch['rows'])
    except (KeyError,IndexError,TypeError,ValueError):
        return False


def validate(state,target):
    """Cheap association check for a trusted, source-bound committed receipt."""
    try:
        branch=state['branches'][target];proof=branch['empty_seed_isometry']
        source=proof['source_branch']
        if (type(source)is not int or not 0<=source<target or
            not direct_empty(state,source) or branch.get('rows') or
            branch.get('complete')is not True or branch.get('seed_excluded')is not True):
            return False
        labels=[v for v,q in state['seeds'][source]['points']]
        target_labels=[v for v,q in state['seeds'][target]['points']]
        return (proof.get('rule')=='empty_same_labeled_seed_isometry' and
                proof.get('faces_sha256')==state['faces_sha256'] and
                proof.get('source_branch_sha256')==digest(state['branches'][source]) and
                proof.get('source_seed_sha256')==digest(state['seeds'][source]) and
                proof.get('target_seed_sha256')==digest(state['seeds'][target]) and
                sorted(labels)==sorted(target_labels)==proof.get('vertex_order') and
                len(labels)==len(set(labels)) and
                proof.get('squared_distance_count')==len(labels)*(len(labels)-1)//2 and
                proof.get('exact_labeled_metrics_equal')is True and
                proof.get('absence_only')is True)
    except (KeyError,IndexError,TypeError,ValueError):
        return False


def find(state,target,deadline):
    """Return a new exact congruence receipt, or None without excluding."""
    import runtime
    from one_parameter import metric
    began=monotonic();seed=state['seeds'][target];labels=sorted(v for v,q in seed['points'])
    if not labels or len(labels)!=len(set(labels)):
        raise ValueError('Distinct nonempty seed labels required')
    candidates=[i for i in range(target) if direct_empty(state,i) and
                sorted(v for v,q in state['seeds'][i]['points'])==labels]
    if not candidates:return None
    if monotonic()>=deadline:raise TimeoutError('Seed congruence allowance')
    points=runtime.unpack(seed['points']);pairs=list(combinations(labels,2))
    def distances(p):
        answer=[]
        for a,b in pairs:
            if monotonic()>=deadline:raise TimeoutError('Seed congruence allowance')
            answer.append(metric.norm(metric.sub(p[a],p[b])))
        return answer
    target_metric=distances(points)
    for source in candidates:
        source_metric=distances(runtime.unpack(state['seeds'][source]['points']))
        if all(a==b for a,b in zip(source_metric,target_metric)):
            return dict(rule='empty_same_labeled_seed_isometry',faces_sha256=state['faces_sha256'],
                        source_branch=source,source_branch_sha256=digest(state['branches'][source]),
                        source_seed_sha256=digest(state['seeds'][source]),target_seed_sha256=digest(seed),
                        vertex_order=labels,squared_distance_count=len(pairs),
                        exact_labeled_metrics_equal=True,
                        squared_distances_exact=[q.text() for q in target_metric],
                        absence_only=True,isometry_may_reverse_orientation=True,
                        seconds=monotonic()-began)
    return None
