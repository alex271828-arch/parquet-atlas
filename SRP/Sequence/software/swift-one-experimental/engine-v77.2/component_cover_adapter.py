"""Scoped component dispatch and completed-result isomorphism transport.

Only exact placement/result data are relabeled. Source search checkpoints stay
immutable; every target gets its own input identity and a bound reuse receipt.
"""
from pathlib import Path
from collections import Counter
from itertools import combinations
from hashlib import sha256
import json
from parameter_attempt import save
from nongonal_components import cyclic_key

PROPER='proper_extension_component_cover'
REUSE='isomorphic-proper-component-result-v1'
def digest(value):return sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def file_hash(path):return sha256(Path(path).read_bytes()).hexdigest()


def _transport(source,piece,source_piece):
    iso=piece['isomorphism'];mapping={int(v):w for v,w in iso['vertex_map'].items()}
    if iso['source_face_sha256']!=digest(source_piece['faces'])or iso['target_face_sha256']!=digest(piece['faces']):raise ValueError('Changed component isomorphism inputs')
    source_labels={v for f in source_piece['faces']for v in f};target_labels={v for f in piece['faces']for v in f}
    if set(mapping)!=source_labels or set(mapping.values())!=target_labels or len(mapping)!=len(set(mapping.values())):raise ValueError('Component map is not a vertex bijection')
    if Counter(cyclic_key([mapping[v]for v in f])for f in source_piece['faces'])!=Counter(map(cyclic_key,piece['faces'])):raise ValueError('Component map does not preserve cyclic faces')
    bank=[];inverse={v:k for k,v in mapping.items()};order=sorted(target_labels)
    for body in source['bank']:
        old_order=body['vertex_order']
        if set(old_order)!=source_labels:raise ValueError('Source placement has different vertices')
        points=dict(zip(old_order,body['coordinates_exact']))
        distances=dict(zip(combinations(old_order,2),body['squared_distances_exact']))
        if len(distances)!=len(old_order)*(len(old_order)-1)//2:raise ValueError('Incomplete source metric vector')
        bank.append(dict(body,vertex_order=order,coordinates_exact=[points[inverse[v]]for v in order],
            squared_distances_exact=[distances[tuple(sorted((inverse[a],inverse[b])))]for a,b in combinations(order,2)]))
    return bank


def validate_complete(target,result,*,root=None,index=None):
    """Cheap completed-producer accounting; no solver replay."""
    try:
        target=Path(target);state=json.loads((target/'state.json').read_text())
        if result.get('complete')is not True:return False
        if state.get('schema')==REUSE:
            if root is None or index is None:return False
            source_index=state['source_component_index']
            if type(source_index)is not int or not 0<=source_index<index:return False
            source=Path(root)/('component-'+str(source_index))
            return (state.get('complete')is True and result.get('kind')==PROPER and result.get('context_free')is True
                and file_hash(source/'state.json')==state['source_state_sha256']
                and file_hash(source/'result.json')==state['source_result_sha256']
                and state['target_result_sha256']==digest(result)
                and state['binding']['coverage_kind']==PROPER)
        if result.get('kind')==PROPER:
            import proper_component_engine
            cover=json.loads((target/'cover.json').read_text())
            return (proper_component_engine.validate_complete(state)
                and cover.get('coverage_complete')is True and cover.get('status')=='COVERED'
                and cover.get('identity',{}).get('constraint_scope')=='component_extension'
                and digest(cover['identity'].get('extension_faces'))==state['identity']['faces_sha256']
                and not cover.get('frontier')and not cover.get('blocked_frontier')
                and state.get('cover_receipt_sha256')==digest(cover))
        if result.get('kind')=='metric_component_cover':
            import rigid_components
            return rigid_components.validate_complete(state)
        return False
    except (OSError,KeyError,TypeError,ValueError):return False


def run(piece,target,deadline,*,binding,selection,index,prior_results,piece_workers=1):
    target=Path(target);target.mkdir(parents=True,exist_ok=True)
    if 'reuse_component'in piece:
        source_index=piece['reuse_component']
        if type(source_index)is not int or not 0<=source_index<index:raise ValueError('Reuse must refer to an earlier component')
        source_target=target.parent/('component-'+str(source_index));source=prior_results[source_index]
        if source.get('kind')!=PROPER or source.get('context_free')is not True or not validate_complete(source_target,source,root=target.parent,index=source_index):raise ValueError('Source is not a complete intrinsic proper component cover')
        identity=dict(caller_binding=binding,faces_sha256=digest(piece['faces']),map_sha256=digest(piece['isomorphism']),
            source_state_sha256=file_hash(source_target/'state.json'),source_result_sha256=file_hash(source_target/'result.json'),coverage_kind=PROPER)
        path=target/'state.json'
        if path.exists():
            state=json.loads(path.read_text());result=json.loads((target/'result.json').read_text())
            if state.get('binding')!=identity or not validate_complete(target,result,root=target.parent,index=index):raise ValueError('Changed isomorphic component receipt')
            return result
        bank=_transport(source,piece,selection['components'][source_index])
        result=dict(kind=PROPER,coverage_kind=PROPER,scope=source['scope'],context_free=True,complete=True,
            admissible_body=False,bank=bank,placements=[[[v,q]for v,q in zip(b['vertex_order'],b['coordinates_exact'])]for b in bank],
            vertex_order=sorted(piece['vertices']),equivalence=source['equivalence'],seconds=0.,reason=None,
            progress=dict(stage='isomorphic_result_reuse'),coverage_complete=True,postprocessing_complete=True)
        state=dict(schema=REUSE,binding=identity,complete=True,source_component_index=source_index,
            source_state_sha256=identity['source_state_sha256'],source_result_sha256=identity['source_result_sha256'],
            target_result_sha256=digest(result),vertex_map=piece['isomorphism']['vertex_map'])
        save(target/'result.json',result);save(path,state);return result
    if piece.get('producer_kind')==PROPER:
        import proper_component_engine
        selected=piece['proper_selection'];path=target/'selection.json'
        if path.exists()and json.loads(path.read_text())!=selected:raise ValueError('Changed proper component selection')
        if not path.exists():save(path,selected)
        return proper_component_engine.run(piece['faces'],target,deadline,binding=binding,
                                          base_face=selected['base_face'],piece_workers=piece_workers)
    import rigid_components
    return rigid_components.run(piece['faces'],target,deadline,binding=binding)
