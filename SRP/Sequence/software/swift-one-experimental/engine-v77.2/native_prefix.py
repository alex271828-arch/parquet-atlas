"""Durable composition of a fold prefix, exact local roots and finite tails.

Only the normal worker publishes bodies. Every artifact records its selected
producer and parents; an unfinished native/root/tail operation stays open.
"""
from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path
import sys
from time import monotonic

import checkpoint_store as C

SCHEMA='normal-native-prefix-v1'
HERE=Path(__file__).resolve().parent
DEPENDENCIES=dict(selection=(),block=('selection',),original=('block',),
    joined=('block','original'),
    reconstruction=('block','original'),parent_input=('original','reconstruction'),
    local_input=('parent_input','reconstruction'))


def digest(value):
    return sha256(json.dumps(value,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()


def read(path):return json.loads(Path(path).read_bytes())
def filehash(path):return sha256(Path(path).read_bytes()).hexdigest()
def save(path,value):C._atomic_write(path,C._bytes(value))


def selected(binding):
    """Select the current frozen package, including already cached helpers."""
    if not isinstance(binding,dict)or not {'input_sha256','source','runtime'}<=set(binding):
        raise ValueError('Complete normal-engine binding required')
    actual={p.name:filehash(p)for p in HERE.iterdir()if p.is_file()and p.suffix in('.py','.c','.h')and not p.name.startswith('test_')}
    if actual!=binding['source']:raise ValueError('Changed normal-engine source inventory')
    for filename in actual:
        if not filename.endswith('.py'):continue
        module=sys.modules.get(filename[:-3])
        if module is not None and (not getattr(module,'__file__',None)or Path(module.__file__).resolve()!=HERE/filename):
            raise ImportError('A foreign normal-engine helper is loaded: '+filename)
    sys.path[:]=[str(HERE)]+[p for p in sys.path if p!=str(HERE)]
    import runtime
    if runtime.identity()!=binding['runtime']:raise ValueError('Changed normal arithmetic runtime')


def _leaf_identity(faces,binding,transition_sha256=None):
    selected(binding)
    import local_exact as E
    arithmetic=E.identity()
    selected(binding)
    result=dict(schema=SCHEMA,faces_sha256=digest(faces),caller=deepcopy(binding),exact_arithmetic=arithmetic)
    if transition_sha256 is not None:result['refinement_transition']=transition_sha256
    return result


def artifact(out,record):
    if not isinstance(record,dict)or set(record)!={'path','sha256'}:raise ValueError('Malformed route artifact')
    path=Path(record['path']);root=Path(out).resolve()
    if path.is_absolute()or '..'in path.parts:raise ValueError('Route artifact must be contained')
    target=(root/path).resolve()
    if not target.is_relative_to(root)or filehash(target)!=record['sha256']:raise ValueError('Changed route artifact')
    return target


def reference(out,path):return dict(path=str(Path(path).relative_to(out)),sha256=filehash(path))


def payload(out,record,expected,stage,parents):
    document=read(artifact(out,record));metadata=document.pop('_native_stage',None)
    if metadata!=dict(binding_sha256=digest(expected),stage=stage,parents=parents,payload_sha256=digest(document)):
        raise ValueError('Changed native stage producer or parent association')
    return document


def stage_artifact(out,state,stage,parents,produce):
    """Adopt an atomic artifact after a crash before its state pointer.

    The self digest detects accidental alteration of an orphan artifact. As with
    all normal checkpoints, adoption trusts this selected producer's execution;
    it is not authentication of arbitrary user-constructed evidence.
    """
    path=out/(stage+'.json')
    if not path.exists():
        document=produce()
        if not isinstance(document,dict)or '_native_stage'in document:raise ValueError('Invalid stage payload')
        metadata=dict(binding_sha256=digest(state['binding']),stage=stage,parents=parents,payload_sha256=digest(document))
        save(path,dict(document,_native_stage=metadata))
    record=reference(out,path)
    if stage in state['artifacts']and state['artifacts'][stage]!=record:raise ValueError('Changed committed stage bytes')
    document=payload(out,record,state['binding'],stage,parents)
    state['artifacts'][stage]=record
    return document


def _dependencies(state,name):
    refined='refinement_transition'in state['binding']
    if name=='joined'and not refined:raise ValueError('Ordinary leaf cannot contain a refinement join')
    if name=='reconstruction'and refined:return ('block','original','joined')
    return DEPENDENCIES[name]


def _join_refs(refinement,original,original_ref):
    def ref(payload,record):
        return dict(artifact_bytes_sha256=record['sha256'],payload_sha256=digest(payload),
                    payload_hash_convention='canonical-json-no-newline-v1')
    return dict(previous_original=ref(refinement['original'],refinement['original_ref']),
        previous_reconstruction=ref(refinement['reconstruction'],refinement['reconstruction_ref']),
        appended_original=ref(original,original_ref))


def _check_refinement(state,out,expected,refinement):
    """Cheap explicit join of trusted append/native/refinement producers."""
    if refinement is None or expected.get('refinement_transition')!=refinement['transition_sha256']:
        raise ValueError('Missing bound refinement transition')
    def data(name):return payload(out,state['artifacts'][name],expected,name,state['stage_parents'][name])
    selection=data('selection');block=data('block');original=data('original')
    joined=data('joined');reconstruction=data('reconstruction')
    if selection!=refinement['selection']:raise ValueError('Changed selected refinement cut')
    import input_field_compiler as F
    import native_planning as P
    ctx=P.validate(block['input_faces'],selection['plan'],selection['cut'])
    F.check_append(refinement['block'],block,ctx,source_sha256=digest(expected['caller']['source']),
        parent_artifact_sha256=refinement['block_ref']['sha256'])
    if original!=block['coefficients']or joined.get('reconstruction')!=reconstruction:
        raise ValueError('Changed enlarged original/refinement reconstruction')
    lineage=reconstruction.get('refinement_lineage',{});old=refinement['reconstruction']
    basis=refinement['positive_basis'];nold=len(refinement['original']['variables'])
    injection=old['active_indices']+list(range(nold,len(original['variables'])))
    theta=[]if old['selected_real_embedding']is None else[old['selected_real_embedding']['variable']]
    native_theta=[]if not theta else['theta']
    expected_fields=dict(schema='trusted-native-prefix-refinement-v2',source_sha256=digest(expected['caller']['source']),
        artifact_refs=_join_refs(refinement,original,state['artifacts']['original']),positive_native_basis=basis,
        basis_text_sha256=basis['basis']['sha256'],
        native_identifier_map=list(map(list,zip(basis['native_variables']+native_theta,old['variables']+theta))),
        coefficient_basis=original['field_basis'],selected_real_embedding=old['selected_real_embedding'],
        append_provenance=block['append'],old_original_rows=len(refinement['original']['equations']),
        appended_original_row_indices=block['append']['appended_equation_indices'],
        solve_variables=[original['variables'][i]for i in injection],solve_to_original_indices=injection)
    if any(lineage.get(k)!=v for k,v in expected_fields.items()):raise ValueError('Changed whole refinement lineage')
    if (reconstruction.get('elimination_steps')!=[]or reconstruction['euclidean_scale']!=old['euclidean_scale']
        or reconstruction['selected_real_embedding']!=old['selected_real_embedding']
        or reconstruction['field']!=original['field']or reconstruction.get('field_basis')!=original['field_basis']
        or reconstruction['original_variables']!=original['variables']
        or reconstruction['original_system_sha256']!=state['artifacts']['original']['sha256']
        or len(reconstruction['original_scalar_map'])!=len(original['variables'])):
        raise ValueError('Changed full refined coordinate/field reconstruction')
    active=reconstruction['active_indices']
    if (active!=sorted(set(active))or any(type(i)is not int or i not in injection for i in active)
        or reconstruction['variables']!=[original['variables'][i]for i in active]
        or reconstruction['native_variables']!=reconstruction['variables']
        or sorted(v for v,p in reconstruction['point_map'])!=block['known_labels']):
        raise ValueError('Changed refined active coordinate or label map')
    solve=joined.get('solve_data',{})
    if (solve.get('schema')!='native-prefix-joined-generators-v2'or solve.get('lineage_sha256')!=digest(lineage)
        or solve.get('variables')!=lineage['solve_variables']or solve.get('field')!=original['field']
        or solve.get('field_basis')!=original['field_basis']or solve.get('payload_hash_convention')!='canonical-json-no-newline-v1'
        or len(solve.get('generator_origins',[]))!=len(solve.get('equations',[]))):
        raise ValueError('Changed retained joined generators')
    import native_refinement as R
    R.check_presentation(lineage.get('parent_presentation'),old,basis,
        _join_refs(refinement,original,state['artifacts']['original']),solve,
        block['append']['appended_equation_indices'])
    return True


def _check_leaf(state,out,expected):
    if state.get('schema')!=SCHEMA or state.get('binding')!=expected:raise ValueError('Changed native route binding')
    if state.get('realization_counts')is not None:raise ValueError('Only the normal worker publishes counts')
    if state.get('faces_sha256')!=expected['faces_sha256']:raise ValueError('Changed normalized faces')
    parents={}
    for name in ('selection','block','original','joined','reconstruction','parent_input','local_input'):
        if name not in state['artifacts']:continue
        declared=state['stage_parents'][name]
        if set(declared)!=set(_dependencies(state,name))or any(k not in parents or parents[k]!=v for k,v in declared.items()):raise ValueError('Missing prior artifact association')
        payload(out,state['artifacts'][name],expected,name,declared)
        parents[name]=state['artifacts'][name]
    if state.get('complete')is True and state.get('status')!='complete':raise ValueError('Inconsistent route completion')
    return True


def _run_leaf(faces,out,deadline,*,binding,seed_plan=None,on_commit=None,refinement=None):
    """Advance saved stages once under the normal worker's absolute deadline."""
    expected=_leaf_identity(faces,binding,None if refinement is None else refinement['transition_sha256']);out=Path(out).resolve();out.mkdir(parents=True,exist_ok=True)
    path=out/'state.json';began=monotonic()
    if path.exists():
        state=read(path);_check_leaf(state,out,expected)
        if state['complete']:
            if not _complete_leaf(state,out,expected,refinement=refinement):raise ValueError('Incomplete committed native cover')
            return state
    else:
        state=dict(schema=SCHEMA,binding=expected,faces_sha256=digest(faces),status='open',complete=False,
            bank=[],realization_counts=None,artifacts={},stage_parents={},stage_seconds={},seconds=0,
            new_stage_seconds={},retained_stage_seconds={},
            stage='planning',reason=None,coverage_kind='native_local_prefix',active_operation=None,
            interrupted_operations=[],prefix_count=None,completed_prefixes=0,unresolved_prefixes=None)
        save(path,state)
    if state['active_operation']is not None:
        state['interrupted_operations'].append(dict(operation=state['active_operation'],lost_seconds=None))
        state['active_operation']=None
    elapsed_committed=began
    def commit(phase):
        nonlocal elapsed_committed
        now=monotonic();state['seconds']+=now-elapsed_committed;elapsed_committed=now
        state['stage']=phase;save(path,state)
        if on_commit is not None:on_commit(phase,state)
    def stage(name,dependencies,producer):
        if monotonic()>=deadline:raise TimeoutError('Native prefix allowance')
        parents={k:state['artifacts'][k]for k in dependencies}
        if name in state['stage_parents']and state['stage_parents'][name]!=parents:raise ValueError('Changed stage dependency graph')
        state['stage_parents'][name]=parents;state['active_operation']=name;commit(name+'_running')
        reused=(out/(name+'.json')).exists()
        started=monotonic();value=stage_artifact(out,state,name,parents,producer)
        seconds=monotonic()-started
        state['stage_seconds'][name]=state['stage_seconds'].get(name,0)+seconds
        timings=state['retained_stage_seconds']if reused else state['new_stage_seconds']
        timings[name]=timings.get(name,0)+seconds
        state['active_operation']=None;commit(name+'_ready');return value
    try:
        import native_planning as planning
        selection=stage('selection',[],lambda:planning.select(faces,seed_plan=seed_plan)if refinement is None else deepcopy(refinement['selection']))
        if not selection['supported']:
            state.update(status='unsupported',reason=selection['reason']);commit('unsupported');return state
        ctx=planning.validate(faces,selection['plan'],selection['cut'])
        if not ctx['supported']:raise ValueError('Saved selected plan lost full finite support')
        import local_metric as M
        import input_field_compiler as F
        import constant_rows
        import local_exact as E
        selected(binding)
        source=digest(binding['source']);live={}
        def compile_block():
            live['block']=(F.compile_local(faces,selection['plan'],selection['cut']['segment_index'],selection['cut']['stage'],
                source_sha256=source)if refinement is None else F.append_local(refinement['block'],ctx,
                    source_sha256=source,parent_artifact_sha256=refinement['block_ref']['sha256']))
            live['system']=live['block'].coefficient_system()
            return live['block'].encode(source_sha256=source)
        block_data=stage('block',['selection'],compile_block)
        def get_block():
            if 'block'not in live:live['block']=F.restore_block(block_data,source_sha256=source,context=ctx)
            return live['block']
        def coefficients():
            return F.original_data(block_data,ctx,source_sha256=source)
        original=stage('original',['block'],coefficients)
        def get_system():
            if 'system'not in live:live['system']=get_block().coefficient_system()
            return live['system']
        def reduction():
            system=get_system();reduced=constant_rows.affine_reduce(system['equations'],system['ring'],system['points'])
            embedding=M.selected_embedding(system['field'],exact_scalar=E.exact_scalar)
            return M.reconstruction_data(get_block(),system,reduced,
                original_system_sha256=state['artifacts']['original']['sha256'],embedding=embedding)
        if refinement is None:
            reconstruction=stage('reconstruction',['block','original'],reduction)
        else:
            import native_refinement as R
            import local_input as I
            def join():
                value=R.join(refinement['original'],refinement['reconstruction'],original,get_system(),
                    append_metadata=block_data,basis_text=refinement['basis_text'],basis_binding=refinement['positive_basis'],
                    artifact_refs=_join_refs(refinement,original,state['artifacts']['original']),source_sha256=source,
                    codec=M,parse_basis=I.parse_basis,affine_reduce=constant_rows.affine_reduce)
                return {k:value[k]for k in ('reconstruction','solve_data')}
            joined=stage('joined',['block','original'],join)
            reconstruction=stage('reconstruction',['block','original','joined'],lambda:deepcopy(joined['reconstruction']))
            _check_refinement(state,out,expected,refinement)
        import local_input as I
        # The original byte hash refers to the committed file, including its
        # producer envelope. Keep that exact object for input-stage binding.
        original_document=read(artifact(out,state['artifacts']['original']))
        parent=stage('parent_input',['original','reconstruction'],lambda:I.prepare(reconstruction,original_document,
            original_bytes_sha256=state['artifacts']['original']['sha256']))
        if reconstruction['inconsistent_by_constant_rows']:
            state.update(empty_witness='constant_rows',bank=[],complete=True,status='complete',reason=None)
            commit('complete')
            if not _complete_leaf(state,out,expected,refinement=refinement):raise ValueError('Unaccounted constant-row exclusion')
            return state
        native=None
        if reconstruction['variables']:
            if monotonic()>=deadline:raise TimeoutError('Native algebra allowance')
            import native_algebra as A
            import native_backend
            state['active_operation']='native_algebra';commit('algebra_running')
            def algebra_commit(phase,value):
                state['algebra_state']=reference(out,out/'algebra/state.json')
                state['native_progress']={k:value.get(k)for k in ('stage','status','native_seconds','interrupted_unmeasured_attempts')}
                commit('algebra_'+phase)
            native=A.run(artifact(out,state['artifacts']['reconstruction']),artifact(out,state['artifacts']['original']),
                out/'algebra',deadline,binding=binding,backend=native_backend.selected(),on_commit=algebra_commit)
            state['active_operation']=None
            state['algebra_state']=reference(out,out/'algebra/state.json');commit('algebra_'+native['status'])
            if native['status']=='empty':
                state.update(empty_witness='native_unit_ideal',bank=[],complete=True,status='complete',reason=None)
                commit('complete')
                if not _complete_leaf(state,out,expected,refinement=refinement):raise ValueError('Unaccounted native unit-ideal exclusion')
                return state
            if native['status']!='lex_ready':state['reason']=native['reason'];commit('open');return state
        def local_input():
            if native is None:return dict(parent,normal_engine_binding=deepcopy(binding))
            basis=A.artifact(out/'algebra',native['basis']).read_text()
            names=['x'+str(i)for i in range(len(reconstruction['variables']))]
            if parent['embedding']:names.append('theta')
            document=I.replace_equations(parent,basis,stage_binding=dict(kind='normal_selected_native_algebra',
                state=state['algebra_state'],binding_sha256=digest(native['binding'])),native_names=names)
            return dict(document,normal_engine_binding=deepcopy(binding))
        document=stage('local_input',['parent_input','reconstruction'],local_input)
        import local_lex as L
        state['active_operation']='real_prefixes';commit('roots_running')
        def root_commit(phase,value):
            state['root_state']=reference(out,out/'roots/state.json')
            state['prefix_count']=len(value['prefixes']);state['unresolved_prefixes']=len(value['frontier'])
            commit('roots_'+phase)
        root_path=out/'roots/state.json'
        previous_root=read(root_path)if root_path.exists()else None
        last_progress=(digest({k:previous_root[k]for k in ('nodes','frontier','prefixes')})
                       if previous_root is not None else None)
        while True:
            roots=L.run(document,out/'roots',deadline,binding=binding,on_commit=root_commit)
            if roots.get('stop_kind')!='chunk':break
            progress=digest({k:roots[k]for k in ('nodes','frontier','prefixes')})
            if progress==last_progress:
                state['reason']='Exact root chunk did not advance';commit('roots_open');return state
            last_progress=progress;state['last_root_chunk']=progress
            if monotonic()>=deadline:break
        state['active_operation']=None
        state['root_state']=reference(out,out/'roots/state.json')
        state['prefix_count']=len(roots['prefixes']);state['unresolved_prefixes']=len(roots['frontier'])
        commit('roots_complete'if roots['complete_local_prefix_cover']else'roots_open')
        if not roots['complete_local_prefix_cover']:
            state['reason']=roots.get('reason','Exact root cover remains open');commit('open');return state
        import native_tails as T
        tail_context=dict(faces=faces,base_face=ctx['base_face'],known_labels=ctx['known_labels'],
            prefixes=roots['prefixes'],complete_local_prefix_cover=True,
            prefix_cover_binding=dict(route=expected,selection=state['artifacts']['selection'],
                block=state['artifacts']['block'],local_input=state['artifacts']['local_input'],root_state=state['root_state']))
        state['active_operation']='finite_tails';commit('tails_running')
        def tail_commit(phase,value):
            state['tail_state']=reference(out,out/'tails/state.json');state['bank']=value['bank']
            state['completed_prefixes']=sum(T.full_result(j.get('result'))for j in value['jobs'])
            state['unresolved_prefixes']=len(value['jobs'])-state['completed_prefixes'];commit('tails_'+phase)
        tails=T.run(tail_context,out/'tails',deadline,binding=binding,on_commit=tail_commit)
        state['active_operation']=None
        state['tail_state']=reference(out,out/'tails/state.json')
        # Match the exact persisted payload before either full-body contract.
        # Geometry bounds use integer label keys live; JSON restores strings.
        # A roundtrip also normalizes tuples, without changing any numeric data.
        state['bank']=json.loads(json.dumps(tails['bank'],allow_nan=False))
        state['completed_prefixes']=sum(T.full_result(j.get('result'))for j in tails['jobs'])
        state['unresolved_prefixes']=len(tails['jobs'])-state['completed_prefixes']
        if tails['complete']:state.update(complete=True,status='complete',reason=None)
        else:state['reason']=tails.get('reason','Finite reconstruction or closed-kernel admissibility remains open')
        selected(binding);commit(state['status'])
        if state['complete']and not _complete_leaf(state,out,expected,refinement=refinement):raise ValueError('Native route completion accounting failed')
        return state
    except (TimeoutError, M.Unsupported if 'M'in locals()else TimeoutError)as error:
        state['reason']=str(error);commit('open');return state


def _complete_leaf(state,out,expected,*,refinement=None):
    """Check trusted producer coverage and exact body association, without replay."""
    _check_leaf(state,out,expected)
    if ('refinement_transition'in expected)!=(refinement is not None):return False
    if state.get('complete')is not True or state.get('status')!='complete'or state.get('active_operation')is not None:return False
    out=Path(out)
    def data(name):return payload(out,state['artifacts'][name],expected,name,state['stage_parents'][name])
    selection=data('selection');block=data('block');original=data('original');reconstruction=data('reconstruction')
    parent=data('parent_input');binding=expected['caller']
    if _leaf_identity(block['input_faces'],binding,expected.get('refinement_transition'))!=expected:return False
    import native_planning
    import input_field_compiler as F
    ctx=native_planning.validate(block['input_faces'],selection['plan'],selection['cut'])
    if (not selection['supported']or not ctx['supported']or digest(block['input_faces'])!=expected['faces_sha256']
        or block['source_sha256']!=digest(binding['source'])or original['source_sha256']!=digest(binding['source'])
        or block['input_plan']!=selection['plan']or block['local_cut']!=selection['cut']
        or block['known_labels']!=ctx['known_labels']or block['fixed_labels']!=sorted(selection['plan']['seed']['reached'])
        or original['field']!=reconstruction['field']or original['variables']!=reconstruction['original_variables']
        or reconstruction['original_system_sha256']!=state['artifacts']['original']['sha256']):return False
    F.check_data(block,ctx,source_sha256=digest(binding['source']))
    if (original!=block['coefficients']
        or reconstruction['euclidean_scale']!=block['euclidean_scale']):return False
    producer=parent.get('producer',{})
    kind='trusted_constant_affine_elimination'if refinement is None else'trusted_native_prefix_refinement_v2'
    if refinement is not None:_check_refinement(state,out,expected,refinement)
    if (producer.get('kind')!=kind
        or producer.get('original_bytes_sha256')!=state['artifacts']['original']['sha256']
        or producer.get('original_payload_sha256')!=digest(read(artifact(out,state['artifacts']['original'])))
        or producer.get('reconstruction_sha256')!=digest(reconstruction)
        or sorted(v for v,p in parent['points'])!=block['known_labels']):return False
    if refinement is not None and producer.get('refinement_lineage')!=reconstruction.get('refinement_lineage'):return False
    witness=state.get('empty_witness')
    if witness=='constant_rows':
        from fractions import Fraction
        return (state['bank']==[]and reconstruction.get('inconsistent_by_constant_rows')is True
            and any(len(row)==1 and all(e==0 for e in row[0][0])and
                0<len(row[0][1])<=reconstruction['field']['degree']and Fraction(row[0][1][0])!=0
                for row in reconstruction['equations']))
    native=None
    if reconstruction['variables']:
        import native_algebra as A
        import native_backend
        native=read(artifact(out,state['algebra_state']))
        algebra_identity=A.identity(artifact(out,state['artifacts']['reconstruction']),artifact(out,state['artifacts']['original']),
            binding,native_backend.selected())[0]
        A.check_state(native,out/'algebra',algebra_identity)
        if witness=='native_unit_ideal':return state['bank']==[]and native['status']=='empty'
        if native['status']!='lex_ready':return False
    elif witness is not None:return False
    document=data('local_input')
    if document.get('normal_engine_binding')!=binding:return False
    if native is None:
        if {k:v for k,v in document.items()if k!='normal_engine_binding'}!=parent:return False
    else:
        producer=document.get('producer',{})
        if (producer.get('kind')!='trusted_native_exact_basis'or producer.get('parent_input_sha256')!=digest(parent)
            or producer.get('parent_producer')!=parent['producer']
            or producer.get('stage_binding')!=dict(kind='normal_selected_native_algebra',state=state['algebra_state'],binding_sha256=digest(native['binding']))
            or producer.get('basis_text_sha256')!=native['basis']['sha256']):return False
        preserved={k:v for k,v in document.items()if k not in('equations','producer','normal_engine_binding')}
        if preserved!={k:v for k,v in parent.items()if k not in('equations','producer')}:return False
    import local_lex as L
    roots=read(artifact(out,state['root_state']))
    L.check_state(roots,L.identity(document,binding),document)
    if not roots['complete_local_prefix_cover']:return False
    import native_tails as T
    context=dict(faces=block['input_faces'],base_face=ctx['base_face'],known_labels=ctx['known_labels'],
        prefixes=roots['prefixes'],complete_local_prefix_cover=True,
        prefix_cover_binding=dict(route=expected,selection=state['artifacts']['selection'],
            block=state['artifacts']['block'],local_input=state['artifacts']['local_input'],root_state=state['root_state']))
    tails=read(artifact(out,state['tail_state']))
    T.check_state(tails,out/'tails',T.identity(context,binding))
    return T.complete(tails)and tails['bank']==state['bank']


def identity(faces,binding):
    import native_chain
    return native_chain.identity(faces,binding)


def run(faces,out,deadline,*,binding,seed_plan=None,on_commit=None):
    import native_chain
    return native_chain.run(faces,out,deadline,binding=binding,seed_plan=seed_plan,on_commit=on_commit)


def check_state(state,out,expected):
    if state.get('schema')==SCHEMA:return _check_leaf(state,out,expected)
    import native_chain
    return native_chain.check_state(state,out,expected)


def complete(state,out,expected):
    if state.get('schema')==SCHEMA:return _complete_leaf(state,out,expected)
    import native_chain
    return native_chain.complete(state,out,expected)
