"""Durable two-chart necessary cover; normal checks do not replay cells.

Every evaluated cell commits its receipt before the tree advances. Five-second
tree snapshots may lag receipts: the retained coarser frontier still covers all
unfinished work, and only context-matching orphan receipts are adopted.
"""
from collections import deque
from fractions import Fraction
from hashlib import sha256
import json
import os
from pathlib import Path
from time import monotonic
import precompile_interval as C

SCHEMA='normal-precompile-two-chart-cover-v2'
REFLECTION_SCHEMA='planar-seed-z-reflection-v1'


def save(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True);tmp=path.with_name('.'+path.name+'.pending')
    with tmp.open('w')as f:
        f.write(json.dumps(value,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n');f.flush();os.fsync(f.fileno())
    os.replace(tmp,path)


def task(identifier):
    if not identifier or identifier[0]not in'DR'or any(c not in'01'for c in identifier[1:]):raise ValueError('Invalid chart path')
    lo,hi=Fraction(-1),Fraction(1)
    for bit in identifier[1:]:
        mid=(lo+hi)/2
        if bit=='0':hi=mid
        else:lo=mid
    return dict(id=identifier,chart='direct'if identifier[0]=='D'else'reciprocal',cell=[str(lo),str(hi)],depth=len(identifier)-1)


def reflection_witness(document):
    """Prove z-reflection fixes this labeled seed and sends t to -t.

    In the two orthonormal charts the cosine coefficient is respectively
    (1-t²)/(1+t²) and its negative. The sine coefficient is 2t/(1+t²)
    in both. Thus q*cos + n*sin is reflected when the two in-plane
    components of n and the z component of q vanish.
    The origin, edge axis and each fixed corner must also be in the plane.
    A singleton rational enclosure [0,0] proves exact vanishing. Reflection
    is an involution on the full extensions of this seed; all sphere signs
    and both surface orientations are included by the absence evaluator.
    """
    frame=document['frame']
    if (frame['kind']!='orthonormal' or document['hinge']['kind'] not in ('circle','hinge')
            or not document['known'] or [v for v,_ in document['known']]!=[v for v,_ in document['seed']]):
        return None
    coordinates=[q[2] for _,q in document['known']]
    coordinates.extend(frame[k][2] for k in ('origin','e','q'))
    coordinates.extend(frame['n'][:2])
    if not all(len(pair)==2 and all(Fraction(value)==0 for value in pair) for pair in coordinates):
        return None
    return dict(schema=REFLECTION_SCHEMA,seed_plane='z=0',chart_map='t -> -t',
                represented_roots=['D1','R1'],reflected_roots=['D0','R0'])


def identity(prepared,*,max_depth=30,cell_max_nodes=128):
    return dict(schema=SCHEMA,source_sha256=C._hash(__file__),cover=prepared.identity,
                reflection=reflection_witness(prepared._data),
                max_depth=max_depth,cell_max_nodes=cell_max_nodes)


def roots(expected):
    return ('D','R') if expected['reflection'] is None else ('D1','R1')


def check(state,expected,out,*,audit=False):
    """Cheap trusted-producer tree accounting; optional receipt-byte audit.

    Normal completion binds the sealed state bytes and its receipt digest list.
    It does not re-read every retained arithmetic proof. The optional audit is
    never an automatic prerequisite for search, resume or completion.
    """
    if state['schema']!=SCHEMA or state['binding']!=expected:raise ValueError('Changed bisection binding')
    seen=set();front=[];excluded=[];pending=[];context=C._digest(expected)
    def visit(key):
        if key in seen:raise ValueError('Duplicate chart branch')
        seen.add(key);depth=len(key)-1;node=state['tree'].get(key)
        if node is None:front.append(key);return
        digest=node.get('receipt_sha256')
        if not isinstance(digest,str)or len(digest)!=64 or any(c not in'0123456789abcdef'for c in digest):raise ValueError('Missing cell receipt digest')
        status=node.get('status')
        if audit:
            raw=(Path(out)/'cells'/(key+'.json')).read_bytes();r=json.loads(raw)
            if sha256(raw).hexdigest()!=digest or r['context']!=context or r['task']!=task(key)or r['status']!=status:
                raise ValueError('Changed interval receipt or association')
        if node['kind']=='excluded':
            if status!='excluded':raise ValueError('Unproved excluded cell')
            excluded.append(key)
        elif node['kind']=='split':
            if status!='pending'or depth>=expected['max_depth']:raise ValueError('Invalid pending split')
            visit(key+'0');visit(key+'1')
        elif node['kind']=='pending':
            if status!='pending'or depth!=expected['max_depth']:raise ValueError('Unretained capped cell')
            pending.append(key)
        else:raise ValueError('Unknown cell state')
    for key in roots(expected):visit(key)
    if (set(state['tree'])!=seen-set(front)or sorted(front)!=sorted(state['frontier'])or len(front)!=len(state['frontier'])
            or state['evaluations']!=len(state['tree'])):raise ValueError('Incomplete or duplicate binary coverage')
    evaluated=sum((Fraction(1,2**(len(x)-1)) for x in excluded),Fraction())
    reflected=evaluated if expected['reflection'] is not None else Fraction()
    full=evaluated+reflected
    complete=not front and not pending
    if complete!=(full==2):raise ValueError('Incomplete full-circle accounting')
    return dict(frontier=len(front),excluded=len(excluded),depth_pending=len(pending),
                evaluated_chart_weight=str(evaluated),reflected_chart_weight=str(reflected),
                excluded_chart_weight=str(full),total_chart_weight='2',complete_exclusion=complete)


def run(prepared,out,deadline,*,max_depth=30,cell_max_nodes=128,on_checkpoint=None):
    if any(type(x)is not int or x<1 for x in(max_depth,cell_max_nodes)):raise ValueError('Positive caps required')
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    expected=identity(prepared,max_depth=max_depth,cell_max_nodes=cell_max_nodes)
    C.validate_prepared(prepared,expected['cover']);path=out/'state.json'
    if path.exists():state=json.loads(path.read_bytes());coverage=check(state,expected,out)
    else:
        state=dict(schema=SCHEMA,binding=expected,frontier=list(roots(expected)),tree={},evaluations=0,seconds=0)
        save(path,state);coverage=check(state,expected,out)
    if coverage['complete_exclusion']:return dict(status='excluded',coverage=coverage,state_sha256=C._hash(path),evaluations=state['evaluations'],seconds=state['seconds'])
    began=monotonic();last_commit=began;queue=deque(state['frontier']);attempted=0;adopted=0;interrupted=0;context=C._digest(expected)
    inflight=None
    # Metadata uses the parent's receipt grace too; reserve a small part of D
    # before starting another cell. Atomic native calls remain nonpreemptible.
    work_deadline=deadline-0.25
    def unfinished(receipt):
        # Also recognize an interrupted orphan written before the explicit
        # marker existed. A timeout is unfinished work, never a split decision.
        value=receipt.get('interrupted')is True or str(receipt.get('reason','')).startswith('TimeoutError:')
        if value and receipt['status']!='pending':raise ValueError('Interrupted cell cannot claim exclusion')
        return value
    def retain_interruption(receipt,source=None):
        destination=out/'interrupted-cells'/(receipt['task']['id']+'-'+C._digest(receipt)+'.json')
        if source is None:save(destination,receipt)
        else:
            destination.parent.mkdir(parents=True,exist_ok=True)
            os.replace(source,destination)
    def commit():
        nonlocal last_commit,state
        now=monotonic();frontier=list(queue);tree=state['tree']
        if inflight is not None:
            # A receipt is durable before any tree/queue mutation. If a signal
            # interrupts that transition, restore its complete parent in the
            # checkpoint and leave the receipt available for cheap adoption.
            # Build the snapshot without mutating the live queue: even a
            # partially appended pair of children cannot escape this guard.
            tree=dict(tree);tree.pop(inflight,None)
            frontier=[inflight]+[key for key in frontier
                if key not in(inflight,inflight+'0',inflight+'1')]
        snapshot=dict(state,tree=tree,frontier=frontier,evaluations=len(tree),
                      seconds=state['seconds']+now-last_commit)
        save(path,snapshot);state=snapshot;last_commit=now
        if on_checkpoint is not None:on_checkpoint(dict(evaluations=state['evaluations'],frontier=len(frontier),seconds=state['seconds']))
    try:
        while queue and monotonic()<work_deadline:
            key=queue[0];t=task(key);receipt=out/'cells'/(key+'.json')
            inflight=key;r=None
            if receipt.exists():
                raw=receipt.read_bytes();r=json.loads(raw)
                if r['context']!=context or r['task']!=t or r['status']not in('excluded','pending'):raise ValueError('Unassociated retained cell receipt')
                if unfinished(r):
                    retain_interruption(r,receipt);r=None;interrupted+=1
                else:adopted+=1
            if r is None:
                answer=C._evaluate_cell(prepared,t['chart'],t['cell'],work_deadline,max_nodes=cell_max_nodes)
                r=dict(context=context,task=t,status=answer['status'],reason=answer['reason'],nodes=answer['nodes'],
                       trace=answer['trace'],future_checks=answer.get('future_checks',0),survivor_words=[s['word']for s in answer['survivors']],seconds=answer['seconds'])
                if 'proximity' in answer:
                    r['proximity']=answer['proximity']
                if 'shared_root_allocations' in answer:
                    r['shared_root_allocations']=answer['shared_root_allocations']
                if answer.get('interrupted')is True:r['interrupted']=True
                if r['status']not in('excluded','pending'):raise ValueError('Unknown cell verdict')
                if unfinished(r):
                    retain_interruption(r);interrupted+=1
                    # The complete parent remains at the head of the frontier.
                    # Its next invocation retries this same cell and depth.
                    break
                save(receipt,r);raw=receipt.read_bytes()
            attempted+=1;node=dict(receipt_sha256=sha256(raw).hexdigest(),status=r['status'])
            if r['status']=='excluded':node['kind']='excluded';children=[]
            elif t['depth']>=max_depth:node['kind']='pending';children=[]
            else:node['kind']='split';children=[key+'0',key+'1']
            state['tree'][key]=node;queue.popleft();queue.extend(children);state['evaluations']=len(state['tree'])
            inflight=None
            if monotonic()-last_commit>=5:commit()
    finally:
        commit()
    coverage=check(state,expected,out);C.validate_prepared(prepared,expected['cover'])
    result=dict(status='excluded'if coverage['complete_exclusion']else'open',coverage=coverage,
                evaluations=state['evaluations'],invocation_cells=attempted,adopted_receipts=adopted,
                interrupted_cells=interrupted,
                seconds=state['seconds'],state_sha256=C._hash(path),body_count=None,finite_seed_image_proved=False)
    save(out/'result.json',result);return result
