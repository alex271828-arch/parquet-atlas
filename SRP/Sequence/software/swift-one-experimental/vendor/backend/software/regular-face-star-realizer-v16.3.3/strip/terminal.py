"""Remember one fair pass at the native strip ceiling. Survivors remain OPEN."""
from hashlib import sha256
import json
import math


def pending_first(cpp, replace):
    # At the final depth and full extension, give untouched queue entries priority
    # on the next invocation. Outside this limit retain the inherited traversal.
    cpp=replace(cpp,' while(!todo.empty()){\n  if(seconds',
        ' vector<Cell> inspected;\n const bool cap=depth==44 && limit==int(sizeof(next_vertices)/sizeof(*next_vertices));\n while(!todo.empty()){\n  if(seconds')
    cpp=replace(cpp,'if(b.level>=depth){keep(b);continue;}',
        'if(b.level>=depth){if(cap)inspected.push_back(b);else keep(b);continue;}')
    return replace(cpp,'todo.pop_front();}out.close();',
        'todo.pop_front();}for(const Cell& b:inspected)keep(b);out.close();')


def record(cp,previous,counts,steps,levels,*,frame=False,seconds=0):
    if cp['depth']!=44 or cp['limit']!=steps or not cp['pending']:return
    old=(previous or {}).get('cap',{})
    n=counts['initial'];visits=counts['visited']
    if not 0<=n+4*counts['split']-visits<=counts['pending']:
        raise ValueError('Invalid unchecked native count')
    state=dict(visits=0,full_pass=False,frame_pass=False,requested_seconds=math.ceil(seconds),
               no_visits=not visits)
    cp['cap']=state
    # A quiet chunk is only one part of a sweep. Any perturbation of the set or
    # ordering restarts the count. Grid identity is its actual binary digest.
    stable=set(map(int,levels))=={44} and not counts['excluded'] and not counts['split'] and cp['pending']==n
    if frame:
        hashes=cp['evidence_sha256']
        grid=hashes.get(f"stage-{cp['stage']:04d}.bin")
        stable=stable and bool(grid) and hashes[cp['raw_frontier']]==hashes[cp['frontier']]
        state['grid']=grid
    if not stable:return
    same=old.get('grid')==state.get('grid')
    state['visits']=min(n,visits+(old.get('visits',0) if same else 0))
    state['full_pass']=state['visits']==n
    if frame:
        passed=any(f['method']=='frame' and f['completed'] and not f.get('time_limited')
                   and not f.get('local_unvisited') and not f.get('limited_groups') for f in cp['filters'])
        state['frame_pass']=passed or (same and old.get('frame_pass',False))
        state['limited_groups']=any(f.get('limited_groups') and not f.get('time_limited') for f in cp['filters'])


def ledger(out,cp,*,save=False):
    if not cp:return
    hashes=cp.get('evidence_sha256',cp.get('evidence',{}))
    path=out/f"stage-{cp['stage']:04d}-cap.json"
    if 'cap' not in cp and path.name not in hashes:return
    expected=json.dumps(cp.get('cap'),sort_keys=True,separators=(',',':')).encode()+b'\n'
    digest=sha256(expected).hexdigest()
    if save:
        tmp=path.with_suffix('.new')
        tmp.write_bytes(expected);tmp.replace(path)
        hashes[path.name]=digest
    elif hashes.get(path.name)!=digest or path.read_bytes()!=expected:
        raise ValueError('Terminal schedule differs from its bound stage ledger')


def reason(cp,*,frame=False,seconds=0):
    state=(cp or {}).get('cap',{})
    if state.get('no_visits') and seconds and math.ceil(seconds)<=state['requested_seconds']:
        return 'No native cell was visited within the allowance; increase --seconds or use whole-body enumeration'
    if not state.get('full_pass'):return None
    if not frame or state['frame_pass']:
        return 'All surviving cells were visited at maximum native resolution; whole-body enumeration remains available'
    if state.get('limited_groups'):
        return 'The native sweep finished, but the frame transition cap left groups unresolved; use whole-body enumeration'
    if seconds and math.ceil(seconds)<=state['requested_seconds']:
        return 'The native sweep finished, but the global frame pass is unfinished; increase --seconds or use whole-body enumeration'
    return None
