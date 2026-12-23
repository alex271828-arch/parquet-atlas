"""Durable same-plan cut enlargement after a completed positive native basis.

No solver or geometry is implemented here. Each leaf uses native_prefix's
existing exact stages; ancestors become immutable when child intent commits.
"""
from copy import deepcopy
from pathlib import Path
from time import monotonic
import native_prefix as N

SCHEMA='normal-native-prefix-chain-v1'
TRANSITION='normal-native-prefix-transition-v1'


def identity(faces,binding):
    base=N._leaf_identity(faces,binding)
    return dict(base,schema=SCHEMA)


def _leaf_expected(expected,entry):
    value=dict(expected,schema=N.SCHEMA)
    if entry['transition']is not None:value['refinement_transition']=N.digest(entry['transition'])
    return value


def _directory(out,index):return Path(out)/('cut-'+str(index).zfill(4))


def _leaf(state,out,index,expected):
    entry=state['leaves'][index];directory=_directory(out,index);path=directory/'state.json'
    if entry['frozen_state']is not None:
        path=N.artifact(out,entry['frozen_state'])
        if path!=directory/'state.json':raise ValueError('Changed frozen leaf location')
    if not path.exists():return None
    value=N.read(path);N._check_leaf(value,directory,_leaf_expected(expected,entry))
    return value


def _data(leaf,directory,name):
    return N.payload(directory,leaf['artifacts'][name],leaf['binding'],name,leaf['stage_parents'][name])


def _positive(leaf,directory,binding):
    if (leaf is None or leaf.get('complete')or leaf.get('active_operation')is not None
        or 'algebra_state'not in leaf):return None
    import native_algebra as A
    import native_backend
    state=A.read(N.artifact(directory,leaf['algebra_state']))
    expected=A.identity(N.artifact(directory,leaf['artifacts']['reconstruction']),
        N.artifact(directory,leaf['artifacts']['original']),binding,native_backend.selected())[0]
    positive=A.positive_basis(state,directory/'algebra',expected)
    if positive is None:return None
    if (leaf.get('bank')or any(k in leaf for k in ('root_state','tail_state'))
        or 'local_input'in leaf['artifacts']or(directory/'local_input.json').exists()
        or(directory/'roots').exists()or(directory/'tails').exists()):
        raise ValueError('Cannot refine a leaf with existing exact/root/tail consumers')
    return positive


def next_selection(selection,faces):
    """Read saved candidates only; no planner or algebraic ranking rerun."""
    import native_planning as P
    if not selection.get('supported'):return None
    plan=selection['plan'];cut=selection['cut'];candidates=[]
    for row in selection['candidates']:
        if row.get('plan')!=plan:continue
        later=row['cut']
        if later['segment_index']!=cut['segment_index']or later['stage']<=cut['stage']:continue
        checked=P.validate(faces,plan,later)
        if (not checked.get('supported')or any(row.get(k)!=v for k,v in checked.items())
            or row.get('plan_sha256')!=P.digest(plan)):
            raise ValueError('Changed retained later-cut support')
        candidates.append(row)
    if not candidates:return None
    chosen=min(candidates,key=lambda row:row['cut']['stage'])
    return dict(deepcopy(chosen),candidates=deepcopy(selection['candidates']),rejected=deepcopy(selection['rejected']))


def _intent(state,out,index,leaf,positive,selection):
    directory=_directory(out,index)
    refs={name:N.reference(out,N.artifact(directory,leaf['artifacts'][name]))
          for name in ('selection','block','original','reconstruction')}
    return dict(schema=TRANSITION,parent_index=index,child_index=index+1,
        parent_state=N.reference(out,directory/'state.json'),parent_binding_sha256=N.digest(leaf['binding']),
        parent_artifacts=refs,parent_algebra=N.reference(out,N.artifact(directory,leaf['algebra_state'])),
        positive_basis=deepcopy(positive),selection=deepcopy(selection))


def _context(state,out,index,expected):
    if index==0:return None
    entry=state['leaves'][index];intent=entry['transition'];parent_index=index-1
    parent=_leaf(state,out,parent_index,expected);directory=_directory(out,parent_index)
    if (parent is None or intent.get('schema')!=TRANSITION or intent.get('parent_index')!=parent_index
        or intent.get('child_index')!=index or intent.get('parent_binding_sha256')!=N.digest(parent['binding'])
        or intent.get('parent_state')!=state['leaves'][parent_index]['frozen_state']):
        raise ValueError('Changed frozen parent transition')
    positive=_positive(parent,directory,expected['caller'])
    if positive is None or positive!=intent['positive_basis']:raise ValueError('Changed completed positive parent')
    if N.reference(out,N.artifact(directory,parent['algebra_state']))!=intent['parent_algebra']:
        raise ValueError('Changed transition native state')
    old_selection=_data(parent,directory,'selection')
    selection=next_selection(old_selection,_data(parent,directory,'block')['input_faces'])
    if selection is None or selection!=intent['selection']:raise ValueError('Changed nearest same-plan target')
    answer=dict(transition_sha256=N.digest(intent),selection=deepcopy(selection),positive_basis=positive)
    for name in ('selection','block','original','reconstruction'):
        actual=N.reference(out,N.artifact(directory,parent['artifacts'][name]))
        if actual!=intent['parent_artifacts'][name]:raise ValueError('Changed parent artifact reference')
        if name!='selection':answer[name]=_data(parent,directory,name);answer[name+'_ref']=actual
    import native_algebra as A
    answer['basis_text']=A.artifact(directory/'algebra',positive['basis']).read_text()
    return answer


def check_state(state,out,expected):
    """Data/source associations only; active observations may lag leaf commits."""
    out=Path(out).resolve()
    if (not isinstance(state,dict)or state.get('schema')!=SCHEMA or state.get('binding')!=expected
        or state.get('realization_counts')is not None or state.get('faces_sha256')!=expected['faces_sha256']):
        raise ValueError('Changed native chain binding')
    leaves=state['leaves'];active=state['active_index'];pending=state['pending_transition']
    if (not isinstance(leaves,list)or not leaves or type(active)is not int or not 0<=active<len(leaves)
        or(pending is not None and(type(pending)is not int or pending!=active+1 or pending!=len(leaves)-1))
        or(pending is None and active!=len(leaves)-1)):
        raise ValueError('Changed cut chain ordering/ownership')
    for i,entry in enumerate(leaves):
        if (not isinstance(entry,dict)or entry.get('directory')!=_directory(out,i).name
            or (i==0)!=(entry.get('transition')is None)
            or (i<len(leaves)-1)!=(entry.get('frozen_state')is not None)):
            raise ValueError('Changed cut directory/frozen ownership')
        leaf=_leaf(state,out,i,expected);refinement=_context(state,out,i,expected)
        if leaf is None:
            if i not in (active,pending)or i<len(leaves)-1:raise ValueError('Missing frozen leaf')
        elif 'reconstruction'in leaf['artifacts']and refinement is not None:
            N._check_refinement(leaf,_directory(out,i),_leaf_expected(expected,entry),refinement)
        if entry['frozen_state']is not None and entry.get('observation')!=entry['frozen_state']:
            raise ValueError('Frozen parent observation changed')
    if state.get('complete')is True and(state.get('status')!='complete'or pending is not None):
        raise ValueError('Incomplete chain cannot claim completion')
    if state.get('terminal_positive')is not None:
        leaf=_leaf(state,out,active,expected);positive=_positive(leaf,_directory(out,active),expected['caller'])
        if (pending is not None or positive!=state['terminal_positive']
            or next_selection(_data(leaf,_directory(out,active),'selection'),_data(leaf,_directory(out,active),'block')['input_faces'])is not None):
            raise ValueError('Changed terminal positive-dimension boundary')
    return True


def complete(state,out,expected):
    out=Path(out).resolve()
    check_state(state,out,expected)
    if (not state['complete']or state['status']!='complete'or state['pending_transition']is not None
        or state['active_operation']is not None):return False
    index=state['active_index'];entry=state['leaves'][index];directory=_directory(out,index)
    if entry['observation']!=N.reference(Path(out),directory/'state.json'):return False
    leaf=_leaf(state,out,index,expected)
    return (leaf is not None and state['bank']==leaf['bank']
        and N._complete_leaf(leaf,directory,_leaf_expected(expected,entry),refinement=_context(state,out,index,expected)))


def run(faces,out,deadline,*,binding,seed_plan=None,on_commit=None):
    expected=identity(faces,binding);out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True)
    path=out/'state.json';started=monotonic()
    if path.exists():
        state=N.read(path);check_state(state,out,expected)
        if state['complete']:
            if not complete(state,out,expected):raise ValueError('Incomplete committed chain')
            return state
        if state.get('terminal_positive')is not None:return state
    else:
        state=dict(schema=SCHEMA,binding=expected,faces_sha256=expected['faces_sha256'],leaves=[
            dict(directory='cut-0000',transition=None,frozen_state=None,observation=None,progress={})],
            active_index=0,pending_transition=None,terminal_positive=None,status='open',complete=False,
            bank=[],realization_counts=None,seconds=0,stage='allocated',reason=None,
            stage_seconds={},new_stage_seconds={},retained_stage_seconds={},active_operation=None,
            interrupted_operations=[],prefix_count=None,completed_prefixes=0,unresolved_prefixes=None,
            coverage_kind='native_local_prefix_chain')
        N.save(path,state)
    last=started
    def commit(phase):
        nonlocal last
        now=monotonic();state['seconds']+=now-last;last=now;state['stage']=phase;N.save(path,state)
        if on_commit is not None:on_commit(phase,state)
    def observe(index,leaf,phase):
        entry=state['leaves'][index];directory=_directory(out,index)
        entry['observation']=N.reference(out,directory/'state.json')
        entry['progress']={k:deepcopy(leaf.get(k))for k in ('stage','seconds','stage_seconds','new_stage_seconds','retained_stage_seconds')}
        for key in ('bank','reason','prefix_count','completed_prefixes','unresolved_prefixes','active_operation','interrupted_operations'):
            state[key]=deepcopy(leaf.get(key))
        for key in ('stage_seconds','new_stage_seconds','retained_stage_seconds'):
            state[key]={e['directory']+':'+k:v for e in state['leaves']for k,v in(e['progress'].get(key)or{}).items()}
        if state['pending_transition']==index and 'reconstruction'in leaf['artifacts']:
            N._check_refinement(leaf,directory,_leaf_expected(expected,entry),_context(state,out,index,expected))
            state['active_index']=index;state['pending_transition']=None
        commit(entry['directory']+':'+phase)
    while True:
        if monotonic()>=deadline:
            state['reason']='Native prefix chain allowance';commit('open');return state
        index=state['pending_transition']if state['pending_transition']is not None else state['active_index']
        entry=state['leaves'][index];directory=_directory(out,index);refinement=_context(state,out,index,expected)
        leaf=_leaf(state,out,index,expected)
        positive=_positive(leaf,directory,binding)if state['pending_transition']is None else None
        if leaf is None or(not leaf.get('complete')and positive is None):
            leaf=N._run_leaf(faces,directory,deadline,binding=binding,seed_plan=seed_plan,
                refinement=refinement,on_commit=lambda phase,value:observe(index,value,phase))
        observe(index,leaf,leaf['stage'])
        if leaf.get('complete'):
            if state['pending_transition']is not None:raise ValueError('Completed child lacks prepared reconstruction')
            if not N._complete_leaf(leaf,directory,_leaf_expected(expected,entry),refinement=refinement):
                raise ValueError('Incomplete final leaf')
            state.update(complete=True,status='complete',reason=None);commit('complete')
            if not complete(state,out,expected):raise ValueError('Unaccounted chain completion')
            return state
        if state['pending_transition']is not None:
            state['reason']=leaf.get('reason')or'Pending child construction remains open';commit('open');return state
        positive=_positive(leaf,directory,binding)
        if positive is None:state['reason']=leaf.get('reason');commit('open');return state
        selection=next_selection(_data(leaf,directory,'selection'),faces)
        if selection is None:
            state['terminal_positive']=positive
            state['reason']='Completed positive-dimensional local ideal has no later same-plan cut';commit('open');return state
        intent=_intent(state,out,index,leaf,positive,selection)
        entry['frozen_state']=intent['parent_state'];entry['observation']=intent['parent_state']
        state['leaves'].append(dict(directory=_directory(out,index+1).name,transition=intent,
            frozen_state=None,observation=None,progress={}))
        state['pending_transition']=index+1
        # This durable intent freezes the parent BEFORE a child directory can
        # exist. Recovery resumes only the allocated child under this identity.
        commit('transition_pending')
