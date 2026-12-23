"""Normal explicit interval mode: association of a full geometric circle cover.

Completed checks restore data only. Exact seed decoding and frame construction
happen once, on first preparation. Surviving cells never supply bodies/counts.
"""
import json
from pathlib import Path
import sys
from time import monotonic
import precompile_interval as C
import precompile_bisection as B

SCHEMA='normal-full-circle-absence-v2'
PRECISION=192
# Nested tangent square roots can require finer boxes than depth 30.
# This work cap changes no exclusion predicate; capped cells remain OPEN.
MAX_DEPTH=96
CELL_MAX_NODES=128
HEIGHT_OPTIONS=dict(epsilon='1/100',parts=2,max_lifts=1,require_zero=True)


def supported(faces,plan,seed_record):
    """Check the lowered finite ancestry and full reached-label domain."""
    vertices=set().union(*map(set,faces));known={v for v,q in seed_record['points']}
    h=plan.get('hinge',{});edge=h.get('edge',[])
    if h.get('kind')not in('circle','hinge')or len(edge)!=2 or len(set(edge))!=2 or not set(edge)<=known:return False
    if h['kind']=='circle':
        if h['vertex']in known:return False
        known.add(h['vertex'])
    else:
        f=faces[h['face']]
        if set(f)&known!=set(edge):return False
        known.update(f)
    for step in plan.get('steps',[]):
        anchors=step.get('anchors',[])
        if len(anchors)!=3 or len(set(anchors))!=3 or not set(anchors)<=known:return False
        if step['kind']=='sphere':
            if step['vertex']in known:return False
            known.add(step['vertex'])
        elif step['kind']=='panel':
            f=faces[step['face']]
            if not set(anchors)<=set(f):return False
            known.update(f)
        else:return False
    return known==vertices and set(plan.get('reached',[]))==vertices


def context(faces,state,bi,binding):
    if not isinstance(binding,dict)or binding.get('interval_full_cover')is not True:raise ValueError('Explicit interval-full-cover binding required')
    if not supported(faces,state['plan'],state['seeds'][bi]):raise ValueError('A checked full one-circle plan is required')
    cover=state['seed_coverage']
    if cover.get('complete')is not True or cover.get('finite_seed_count')!=len(state['seeds'])or len(state['branches'])!=len(state['seeds']):raise ValueError('Incomplete seed association')
    import runtime
    actual=runtime.identity()
    if binding.get('runtime')!=actual:raise ValueError('Changed current interval runtime')
    modules={'precompile_cover.py':sys.modules[__name__],'precompile_interval.py':C,'precompile_bisection.py':B}
    for name,module in modules.items():
        if Path(module.__file__).resolve()!=Path(__file__).resolve().with_name(name):raise ValueError('Foreign interval module')
        if binding.get('source',{}).get(name)!=C._hash(module.__file__):raise ValueError('Changed current interval source')
    for name,digest in C.auxiliary_sources().items():
        if binding.get('source',{}).get(name)!=digest:raise ValueError('Changed current interval auxiliary source')
    return dict(schema=SCHEMA,caller=binding,faces_sha256=C._digest(faces),plan_sha256=C._digest(state['plan']),
                seed_record_sha256=C._digest(state['seeds'][bi]),seed_cover_sha256=C._digest(cover),
                branch_index=bi,external_prefix=bool(state.get('external_prefix')))


def directory(out,bi,state):
    # Every independent plan keeps its entire interval proof/frontier namespace.
    return Path(out)/'interval-covers'/C._digest(state['plan'])/('seed-'+str(bi))


def closed_depth_cap(reference):
    coverage=reference['coverage']
    return (reference.get('complete_exclusion')is False and coverage.get('complete_exclusion')is False
            and coverage.get('frontier')==0 and coverage.get('depth_pending',0)>0)


def restore(faces,state,bi,out,binding):
    """Rebuild EXPECTED identity from the current caller and loaded sources."""
    import runtime
    caller=context(faces,state,bi,binding);G,_,_=C._selected(runtime)
    path=directory(out,bi,state)/'prepared.json';raw=path.read_bytes();saved=json.loads(raw);data=saved['document']
    if data['faces']!=faces or data['plan']!=state['plan']:raise ValueError('Changed prepared input or plan')
    if data['seed']!=state['seeds'][bi]['points']:raise ValueError('Changed prepared exact seed')
    expected=dict(schema=C.SCHEMA,source_sha256=C._hash(C.__file__),selected_sources=C.PINS,
                  auxiliary_sources=C.auxiliary_sources(),runtime=runtime.identity(),
                  arb_extension_sha256=C._hash(sys.modules[C.arb.__module__].__file__),precision=PRECISION,
                  caller=caller,prepared_sha256=C._digest(data),faces_sha256=C._digest(faces),
                  plan_sha256=C._digest(state['plan']),seed_sha256=C._digest(data['seed']))
    if saved['identity']!=expected:raise ValueError('Changed prepared cover association')
    prepared=C.Prepared(C._json(data),C._json(expected),G);C.validate_prepared(prepared,expected)
    return prepared,C._hash(path)


def verify_branch(faces,state,bi,out,binding):
    branch=state['branches'][bi]
    if 'interval_full_cover'not in branch:
        if branch.get('exclusion_kind')=='interval_full_cover':raise ValueError('Missing numerical absence reference')
        return None
    ref=branch['interval_full_cover']
    if not isinstance(ref,dict)or ref.get('schema')!=SCHEMA:raise ValueError('Invalid numerical cover reference')
    if out is None:raise ValueError('Interval cover artifact directory required')
    expected_path=str(directory(out,bi,state).relative_to(Path(out)))
    if ref.get('path')!=expected_path:raise ValueError('Interval cover belongs to another branch')
    prepared,prepared_hash=restore(faces,state,bi,out,binding)
    if ref.get('prepared_sha256')!=prepared_hash:raise ValueError('Changed immutable prepared artifact')
    path=directory(out,bi,state)/'state.json';raw=path.read_bytes();saved=json.loads(raw)
    coverage=B.check(saved,B.identity(prepared,max_depth=MAX_DEPTH,cell_max_nodes=CELL_MAX_NODES),path.parent)
    if branch.get('complete')or branch.get('seed_excluded')or ref.get('complete_exclusion'):
        if (branch.get('complete')is not True or branch.get('seed_excluded')is not True or branch.get('rows')
            or ref.get('complete_exclusion')is not True or not coverage['complete_exclusion']
            or ref.get('state_sha256')!=C._hash(path)or ref.get('coverage')!=coverage):
            raise ValueError('Unfinished or changed numerical absence cover')
    if branch.get('interval_stop_kind')is not None:
        if (branch['interval_stop_kind']!='depth_cap' or not closed_depth_cap(dict(complete_exclusion=coverage['complete_exclusion'],coverage=coverage))):
            raise ValueError('Interval scheduling stop lost its closed depth-cap frontier')
    # Active artifact may have advanced past the outer observation. Its own
    # current identity and complete tree are authoritative; no stale hash gate.
    return coverage


def verify_selection(faces,state,out,binding):
    """Bind an optional cost receipt without rerunning its scoring rule."""
    global_hash=state.get('planning',{}).get('interval_order_sha256')
    local=state.get('interval_plan_selection')
    if global_hash is None and local is None:return
    if out is None or binding is None:raise ValueError('Interval order artifact context required')
    if global_hash is not None and local is not None:raise ValueError('Ambiguous interval plan association')
    folder=Path(out)if global_hash is not None else Path(out).parent
    expected_hash=global_hash if global_hash is not None else local['order_sha256']
    raw=(folder/'interval-plan-order.json').read_bytes();receipt=json.loads(raw)
    if C._hash(folder/'interval-plan-order.json')!=expected_hash:raise ValueError('Changed interval cost receipt')
    pool=json.loads((folder/'plans.json').read_bytes())
    seed_labels=None if global_hash is not None else state['plan']['seed_vertices']
    from parameter_engine import check_interval_order
    order=check_interval_order(receipt,faces,pool,binding,seed_labels=seed_labels)
    selected=state['selected_plan_index']if global_hash is not None else local['candidate_index']
    if selected not in order or C._digest(state['safe_plan'])!=C._digest(pool['plans'][selected]):
        raise ValueError('Retained interval plan differs from selected candidate')


def verify_all(faces,state,out,binding):
    verify_selection(faces,state,out,binding)
    for bi,branch in enumerate(state.get('branches',[])):
        if 'interval_full_cover'in branch or branch.get('exclusion_kind')=='interval_full_cover':verify_branch(faces,state,bi,out,binding)


def run_branch(faces,state,bi,out,deadline,binding,on_progress=None):
    import runtime
    caller=context(faces,state,bi,binding);folder=directory(out,bi,state);path=folder/'prepared.json'
    if not path.exists():
        if monotonic()>=deadline:raise TimeoutError('Full-circle preparation allowance')
        seed=runtime.unpack(state['seeds'][bi]['points'])
        prepared=C.prepare(faces,state['plan'],seed,deadline,runtime=runtime,binding=caller,precision=PRECISION,
                           height_options=HEIGHT_OPTIONS)
        B.save(path,dict(document=json.loads(prepared.document),identity=prepared.identity))
    prepared,prepared_hash=restore(faces,state,bi,out,binding)
    result=B.run(prepared,folder,deadline,max_depth=MAX_DEPTH,cell_max_nodes=CELL_MAX_NODES,on_checkpoint=on_progress)
    return dict(schema=SCHEMA,path=str(folder.relative_to(Path(out))),prepared_sha256=prepared_hash,
                state_sha256=result['state_sha256'],complete_exclusion=result['coverage']['complete_exclusion'],
                coverage=result['coverage'],evaluations=result['evaluations'],seconds=result['seconds'])
