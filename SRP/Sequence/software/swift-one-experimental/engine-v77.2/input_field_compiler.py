"""Canonical base-only local compiler with native input-field checkpoints.

The selected normal coordinator owns full source/runtime/input binding. This
module reuses its checked plan/lowering and coefficient codec, not old expanded
expression restoration. It does not solve or classify the local system.
"""
from copy import deepcopy
from itertools import combinations
import sympy as S
import local_metric as codec
import native_planning as planning
import structural
import symbolic_plan
from polygon_field import PolygonField,Unsupported as FieldUnsupported
from field_block import FieldBlock

SCHEMA='native-input-field-append-block-v1'
PRODUCER='canonical_weighted_input_polygon_field'
Unsupported=codec.Unsupported
digest=codec.digest


def _source(value):
    if (not isinstance(value,str)or len(value)!=64
        or any(c not in '0123456789abcdef'for c in value)):
        raise ValueError('Selected full source-map SHA256 required')
    return value


def _field_record(field):
    return dict(schema='native-input-cosine-table-v1',sizes=list(field.sizes),
        field=codec.field_info(field.K),field_basis=codec.coefficient_basis(field.K),
        cosines=[[n,codec.coefficient(field.K,field.cosine(n))]for n in field.sizes])


def _restore_field(record,K):
    """Use the once-hydrated selected K; never discover an expression field."""
    from fractions import Fraction
    if (record['field']!=codec.field_info(K)or record['field_basis']!=codec.coefficient_basis(K)):
        raise ValueError('Changed input-cosine selected field')
    images={}
    for n,coefficients in record['cosines']:
        if n in images:raise ValueError('Repeated input cosine')
        if not isinstance(coefficients,list)or len(coefficients)>(1 if K.is_QQ else K.mod.degree()):
            raise ValueError('Malformed input-cosine coefficients')
        native=[]
        for text in coefficients:
            if not isinstance(text,str):raise ValueError('Exact input-cosine coefficient required')
            q=Fraction(text)
            if str(q)!=text:raise ValueError('Noncanonical input-cosine coefficient')
            native.append(S.QQ(q.numerator,q.denominator))
        if K.is_QQ:
            if len(native)!=1:raise ValueError('Rational input cosine required')
            value=native[0]
        else:value=K.new(native)
        if codec.coefficient(K,value)!=coefficients:raise ValueError('Noncanonical input-cosine image')
        images[n]=value
    field=PolygonField.from_images(record['sizes'],K,images)
    if _field_record(field)!=record:raise ValueError('Changed input-cosine record')
    return field


def _instructions(faces,plan,cut,data):
    """One checked traversal shared by layout and arithmetic execution."""
    known=set(faces[plan['seed']['base_face']]);instructions=[]
    for index,segment in enumerate(plan['segments']):
        parameter=segment['parameter'];anchors=parameter['anchors']
        if parameter['kind']=='circle':
            vertex=parameter['vertex']
            instructions.append(dict(kind='circle',vertex=vertex,anchors=list(anchors)))
            known.add(vertex)
        elif parameter['kind']=='hinged_face':
            fi=parameter['face'];face=faces[fi]
            vertex=face[(face.index(anchors[0])+2)%len(face)]
            provenance=dict(face=fi,anchors=list(anchors),circle_vertex=vertex)
            instructions.append(dict(kind='circle',vertex=vertex,anchors=list(anchors),hinged_face_parameter=provenance))
            instructions.append(dict(kind='panel',face=fi,anchors=[*anchors,vertex],hinged_face_parameter=True))
            known.update(face)
        else:raise Unsupported('Unsupported checked local parameter')
        steps=segment['tail']['steps']
        if index==cut['segment_index']:steps=steps[:cut['stage']]
        lowered,reached=symbolic_plan.lower_steps(faces,steps,known,data)
        instructions.extend(deepcopy(lowered));known=reached
    return planning._semantic(instructions),known


def _requirements(faces,field):
    records={}
    for fi,face in enumerate(faces):
        for i,j in combinations(range(len(face)),2):
            pair=tuple(sorted((face[i],face[j])))
            records.setdefault(pair,[]).append(dict(value=field.chord(len(face),j-i),face=fi,positions=[i,j]))
    return records


def _layout(instructions,seed,weights):
    """Only fixed seed arithmetic; moving circles have no selected pivot."""
    names=[];pivots=[]
    for ordinal,step in enumerate(instructions):
        kind=step['kind'];pivot=None
        if kind=='circle':
            a,b=step['anchors']
            if a in seed and b in seed:
                normal=tuple(2*w*(y-x)for w,x,y in zip(weights,seed[a],seed[b]))
                pivot=next((i for i,x in enumerate(normal)if x),None)
            axes=tuple(i for i in range(3)if i!=pivot)
        elif kind=='sphere':axes=(0,1,2)
        elif kind=='panel':axes=()
        else:raise Unsupported('Unexpected lowered finite operation')
        names.extend('v'+str(ordinal)+'_'+str(axis)for axis in axes);pivots.append(pivot)
    return names,pivots


def _execute(block,instructions,requirements,pivots,*,start=0):
    """Shared arithmetic dispatch; continuation enters strictly after old events."""
    def radii(vertex,anchors):
        return [requirements[tuple(sorted((vertex,a)))][0]['value']for a in anchors]
    for ordinal in range(start,len(instructions)):
        step=instructions[ordinal];kind=step['kind']
        if kind=='circle':
            block.circle(step['vertex'],step['anchors'],radii(step['vertex'],step['anchors']))
            if block.events[-1]['pivot']!=pivots[ordinal]:raise ValueError('Fixed pivot layout changed')
        elif kind=='sphere':
            block.sphere(step['vertex'],step['anchors'],radii(step['vertex'],step['anchors']))
            block.events[-1]['noncollinearity']=deepcopy(step['noncollinearity'])
        else:block.panel(block.input_faces[step['face']],step['anchors'],step['face'])
        if 'hinged_face_parameter'in step:
            block.events[-1]['hinged_face_parameter']=deepcopy(step['hinged_face_parameter'])


class NativeBlock:
    """Small adapter to the unchanged original/reconstruction sparse codecs."""
    def __init__(self,backend,metadata):
        self.backend=backend;self.metadata=deepcopy(metadata)
        self.variables=backend.variables;self.equations=backend.equations;self.points=backend.points
        self.scale=tuple(S.sympify(x)for x in metadata['euclidean_scale'])

    def coefficient_system(self):return self.backend.coefficient_system()

    def encode(self,*,source_sha256):
        if _source(source_sha256)!=self.metadata['source_sha256']:raise ValueError('Changed producer source')
        return dict(deepcopy(self.metadata),coefficients=codec.coefficient_data(
            self,self.coefficient_system(),source_sha256=source_sha256))


def compile_local(faces,plan,segment_index,stage,*,source_sha256):
    try:
        return _compile_local(faces,plan,segment_index,stage,source_sha256=source_sha256)
    except FieldUnsupported as error:
        raise Unsupported(str(error))from error


def _compile_local(faces,plan,segment_index,stage,*,source_sha256):
    """Construct one canonical base-only complete-parameter local cover."""
    _source(source_sha256);faces=deepcopy(faces);plan=deepcopy(plan)
    cut=dict(segment_index=segment_index,stage=stage)
    context=planning.validate(faces,plan,cut)
    if not context.get('supported'):raise Unsupported(context.get('reason','Unsupported local plan'))
    if plan!=context['plan']:raise ValueError('Selected semantic plan required; remove timing metadata before binding')
    data=structural.prepare(faces)
    instructions,known=_instructions(faces,plan,cut,data)
    if sorted(known)!=context['known_labels']:raise ValueError('Instruction lowering lost local labels')
    field=PolygonField([len(f)for f in faces]);base=context['base_face'];labels=faces[base]
    seed,weights,scale=field.weighted_seed(len(labels),labels)
    names,pivots=_layout(instructions,seed,weights)
    if len(names)!=context['incidence']['coordinate_estimate']:
        raise ValueError('Exact variable layout differs from checked construction count')
    block=FieldBlock(field,len(labels),labels,names);block.input_faces=faces
    requirements=_requirements(faces,field)
    for pair,rows in requirements.items():
        if set(pair)<=set(seed):
            for row in rows:
                if block.squared(*(block.points[v]for v in pair))-row['value']:
                    raise ValueError('Canonical seed violates an original input chord')
    _execute(block,instructions,requirements,pivots)
    if sorted(block.points)!=context['known_labels']:raise ValueError('Native block lost local labels')
    block.original_chords(faces);block.coefficient_system()
    metadata=dict(schema=SCHEMA,producer=PRODUCER,source_sha256=source_sha256,
        input_sha256=digest(faces),plan_sha256=digest(plan),context_sha256=digest(context),
        input_faces=faces,input_plan=plan,local_cut=cut,base_face=base,
        fixed_labels=sorted(seed),known_labels=sorted(block.points),
        deferred_labels=sorted(set(data['vertices'])-set(block.points)),field_sizes=list(field.sizes),
        instructions=instructions,instructions_sha256=digest(instructions),events=deepcopy(block.events),
        euclidean_scale=['1',S.sstr(scale['original_expression']),'1'],
        scale_rule='positive_sin_2pi_over_base_size',
        scale_definition=dict(base_size=len(labels),expression='sin(2*pi/'+str(len(labels))+')',positive=True),
        weights=[codec.coefficient(field.K,w)for w in weights],
        field_context=_field_record(field),field_context_sha256=digest(_field_record(field)),append=None,
        completion=dict(local_system_solved=False,realization_enumeration_complete=False),
        scope='One canonical base-only local necessary cover; all roots/components and full finite-tail admissibility remain.')
    result=NativeBlock(block,metadata)
    check_data(result.encode(source_sha256=source_sha256),context,source_sha256=source_sha256)
    return result


def check_data(data,context,*,source_sha256):
    """Cheap association of trusted selected-producer bytes, not a replay."""
    _source(source_sha256)
    if (not isinstance(data,dict)or data.get('schema')!=SCHEMA or data.get('producer')!=PRODUCER
        or data.get('source_sha256')!=source_sha256 or not context.get('supported')):
        raise ValueError('Changed input-field block producer/source/context')
    faces=data['input_faces'];plan=data['input_plan'];base=context['base_face']
    if (data['input_sha256']!=digest(faces)or data['input_sha256']!=context['input_face_sha256']
        or data['plan_sha256']!=digest(plan)or plan!=context['plan']or data['local_cut']!=context['cut']
        or data['context_sha256']!=digest(context)or data['base_face']!=base
        or data['field_sizes']!=sorted(set(map(len,faces)))
        or data['fixed_labels']!=sorted(faces[base])or data['fixed_labels']!=context['seed_labels']
        or data['known_labels']!=context['known_labels']
        or data['deferred_labels']!=sorted(set().union(*map(set,faces))-set(context['known_labels']))
        or data['instructions_sha256']!=digest(data['instructions'])
        or len(data['events'])!=len(data['instructions'])
        or data['scale_rule']!='positive_sin_2pi_over_base_size'
        or data['scale_definition']!=dict(base_size=len(faces[base]),expression='sin(2*pi/'+str(len(faces[base]))+')',positive=True)
        or not isinstance(data['euclidean_scale'],list)or len(data['euclidean_scale'])!=3
        or data['euclidean_scale'][0]!='1'or data['euclidean_scale'][2]!='1'
        or not isinstance(data['euclidean_scale'][1],str)or not data['euclidean_scale'][1]
        or data['completion']!=dict(local_system_solved=False,realization_enumeration_complete=False)):
        raise ValueError('Changed input-field block construction association')
    original=data['coefficients']
    if (original.get('schema')!='native-local-metric-coefficients-v1'
        or original.get('source_sha256')!=source_sha256 or original.get('guards')!=[]
        or sorted(v for v,p in original['points'])!=data['known_labels']
        or len(original['points'])!=len(data['known_labels'])
        or any(row['index']!=i for i,row in enumerate(original['equations']))):
        raise ValueError('Changed original coefficient payload association')
    field=data['field_context']
    if (field.get('schema')!='native-input-cosine-table-v1'or field.get('sizes')!=data['field_sizes']
        or field.get('field')!=original['field']or field.get('field_basis')!=original['field_basis']
        or data['field_context_sha256']!=digest(field)
        or [n for n,c in field['cosines']]!=data['field_sizes']):
        raise ValueError('Changed saved input-cosine/selected-field association')
    append=data.get('append')
    if append is not None:
        for key in ('parent_payload_sha256','parent_artifact_sha256'):_source(append[key])
        counts=[append[k]for k in ('old_instruction_count','old_equation_count','old_variable_count')]
        if any(type(n)is not int or n<0 for n in counts):raise ValueError('Malformed prefix counts')
        ni,ne,nv=counts
        if (append.get('schema')!='native-field-prefix-append-v1'
            or ni>=len(data['instructions'])or ne>len(original['equations'])or nv>len(original['variables'])
            or append['old_cut']['segment_index']!=data['local_cut']['segment_index']
            or append['old_cut']['stage']>=data['local_cut']['stage']
            or append['old_to_new_indices']!=list(range(nv))
            or append['new_variable_indices']!=list(range(nv,len(original['variables'])))
            or append['appended_equation_indices']!=list(range(ne,len(original['equations'])))
            or not set(append['old_known_labels'])<=set(data['known_labels'])
            or any(s['kind']not in ('sphere','panel')for s in data['instructions'][ni:])):
            raise ValueError('Changed prefix append association')
    return True


def original_data(data,context,*,source_sha256):
    check_data(data,context,source_sha256=source_sha256)
    return deepcopy(data['coefficients'])


def check_append(previous,current,target_context,*,source_sha256,parent_artifact_sha256):
    """Pure-data parent/child join for bound trusted producer artifacts.

    No hydration, field reconstruction, old operation or coefficient equality
    calculation occurs. The coordinator separately verifies artifact bytes.
    """
    _source(parent_artifact_sha256)
    old_context=planning.validate(previous['input_faces'],previous['input_plan'],previous['local_cut'])
    check_data(previous,old_context,source_sha256=source_sha256)
    check_data(current,target_context,source_sha256=source_sha256)
    a=current['append'];old=previous['coefficients'];new=current['coefficients']
    if not isinstance(a,dict):raise ValueError('A bound append record is required')
    for key in ('input_faces','input_plan','input_sha256','plan_sha256','base_face','fixed_labels',
                'field_sizes','field_context','field_context_sha256','weights','euclidean_scale','scale_rule','scale_definition'):
        if current[key]!=previous[key]:raise ValueError('Changed prefix '+key)
    ni=len(previous['instructions']);ne=len(old['equations']);nv=len(old['variables'])
    if (a['parent_artifact_sha256']!=parent_artifact_sha256 or a['parent_payload_sha256']!=digest(previous)
        or a['old_cut']!=previous['local_cut']or a['old_known_labels']!=previous['known_labels']
        or [a['old_instruction_count'],a['old_equation_count'],a['old_variable_count']]!=[ni,ne,nv]
        or current['instructions'][:ni]!=previous['instructions']or current['events'][:ni]!=previous['events']
        or new['variables'][:nv]!=old['variables']):
        raise ValueError('Changed exact old prefix association')
    extra=len(new['variables'])-nv
    def padded(terms):return [[list(m)+[0]*extra,deepcopy(c)]for m,c in terms]
    for row,after in zip(old['equations'],new['equations'][:ne]):
        expected=deepcopy(row);expected['terms']=padded(row['terms'])
        if after!=expected:raise ValueError('Changed retained original equation')
    points=dict(new['points'])
    for label,point in old['points']:
        if points.get(label)!=[padded(p)for p in point]:raise ValueError('Changed retained point map')
    old_known=set(previous['known_labels']);known=set(current['known_labels']);occurrences=[];by_pair={}
    for fi,face in enumerate(current['input_faces']):
        for i,j in combinations(range(len(face)),2):
            pair=tuple(sorted((face[i],face[j])))
            by_pair.setdefault(pair,[]).append(dict(face=fi,positions=[i,j],pair=list(pair)))
    for pair,records in by_pair.items():
        if set(pair)<=known and not set(pair)<=old_known:occurrences.extend(records)
    actual=[dict(face=row['provenance']['source']['face'],positions=row['provenance']['source']['positions'],
                 pair=row['provenance']['pair'])for row in new['equations'][ne:]if row['kind']=='original_chord']
    if occurrences!=a['new_literal_chord_occurrences']or actual!=occurrences:
        raise ValueError('Changed appended literal chord occurrences')
    return True


class _Hydrated:
    def __init__(self,system,original):
        self.system=system;self.variables=system['variables'];self.points=system['points']
        self.equations=[dict(expression=p,kind=r['kind'],provenance=deepcopy(r['provenance']))
            for p,r in zip(system['equations'],original['equations'])]
    def coefficient_system(self):return self.system


def restore_block(data,*,source_sha256,context=None):
    """Hydrate verified sparse bytes; never recompile/rediscover coefficients."""
    if context is None:context=planning.validate(data['input_faces'],data['input_plan'],data['local_cut'])
    check_data(data,context,source_sha256=source_sha256)
    original=data['coefficients']
    system=codec.restore_coefficient_system(original,source_sha256=source_sha256)
    field=_restore_field(data['field_context'],system['field'])
    backend=FieldBlock.from_native(field,len(data['input_faces'][data['base_face']]),
        data['input_faces'][data['base_face']],original['variables'],system,original['equations'],data['events'])
    backend.input_faces=deepcopy(data['input_faces'])
    if [codec.coefficient(field.K,w)for w in backend.weights]!=data['weights']:
        raise ValueError('Changed saved weighted metric')
    metadata={k:deepcopy(v)for k,v in data.items()if k!='coefficients'}
    block=NativeBlock(backend,metadata)
    if block.encode(source_sha256=source_sha256)!=data:raise ValueError('Native block failed sparse roundtrip')
    return block


def append_local(previous,target_context,*,source_sha256,parent_artifact_sha256):
    """Append a checked finite suffix in the saved input field, never recompile.

    The coordinator owns immutable parent-artifact byte/hash verification and
    the completed-positive-basis gate. This layer only constructs a necessary
    enlarged block; it neither solves nor asserts dimension or completion.
    """
    _source(parent_artifact_sha256);faces=previous['input_faces'];plan=previous['input_plan']
    old_context=planning.validate(faces,plan,previous['local_cut'])
    check_data(previous,old_context,source_sha256=source_sha256)
    target=planning.validate(faces,plan,target_context['cut'])
    if not target.get('supported')or target!=target_context:raise ValueError('Changed target support context')
    old_cut=previous['local_cut'];cut=target['cut']
    if (cut['segment_index']!=old_cut['segment_index']or cut['stage']<=old_cut['stage']
        or not set(previous['known_labels'])<=set(target['known_labels'])):
        raise ValueError('A strictly later same-plan cut is required')
    data=structural.prepare(faces);instructions,known=_instructions(faces,plan,cut,data)
    old_count=len(previous['instructions'])
    if (instructions[:old_count]!=previous['instructions']or len(instructions)<=old_count
        or sorted(known)!=target['known_labels']
        or any(s['kind']not in ('sphere','panel')for s in instructions[old_count:])):
        raise ValueError('Append must retain the exact old instruction prefix and finite suffix')
    system=codec.restore_coefficient_system(previous['coefficients'],source_sha256=source_sha256)
    field=_restore_field(previous['field_context'],system['field'])
    base=previous['base_face'];labels=faces[base];seed,weights,scale=field.weighted_seed(len(labels),labels)
    names,pivots=_layout(instructions,seed,weights)
    if (names[:len(system['variables'])]!=previous['coefficients']['variables']
        or len(names)!=target['incidence']['coordinate_estimate']):
        raise ValueError('Append changed the old coordinate-name prefix')
    if [codec.coefficient(field.K,w)for w in weights]!=previous['weights']:
        raise ValueError('Changed saved weighted metric')
    block=FieldBlock.from_native(field,len(labels),labels,names,system,
        previous['coefficients']['equations'],previous['events'])
    block.input_faces=deepcopy(faces)
    _execute(block,instructions,_requirements(faces,field),pivots,start=old_count)
    occurrences=block.original_chords(faces,previous_known=previous['known_labels'])
    if sorted(block.points)!=target['known_labels']:raise ValueError('Appended block lost known labels')
    block.coefficient_system()
    ne=len(previous['coefficients']['equations']);nv=len(system['variables'])
    metadata={k:deepcopy(v)for k,v in previous.items()if k!='coefficients'}
    metadata.update(local_cut=deepcopy(cut),context_sha256=digest(target),
        known_labels=sorted(block.points),deferred_labels=sorted(set(data['vertices'])-set(block.points)),
        instructions=deepcopy(instructions),instructions_sha256=digest(instructions),events=deepcopy(block.events),
        append=dict(schema='native-field-prefix-append-v1',parent_payload_sha256=digest(previous),
            parent_artifact_sha256=parent_artifact_sha256,old_cut=deepcopy(old_cut),
            old_instruction_count=old_count,old_equation_count=ne,old_variable_count=nv,
            old_known_labels=list(previous['known_labels']),old_to_new_indices=list(range(nv)),
            new_variable_indices=list(range(nv,len(names))),
            appended_equation_indices=list(range(ne,len(block.equations))),
            new_literal_chord_occurrences=occurrences))
    result=NativeBlock(block,metadata)
    encoded=result.encode(source_sha256=source_sha256)
    check_append(previous,encoded,target,source_sha256=source_sha256,parent_artifact_sha256=parent_artifact_sha256)
    return result
