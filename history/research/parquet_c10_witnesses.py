"""Reread decagonal stars of actual closed models in the residual face budget."""
from collections import Counter, defaultdict
from functools import cache

from parquet_c10_pent import ALLOWED, BASE
from parquet_c20_collar import code
from parquet_sixty_q27_three_triangle_regular_cores import references
from parquet_trivalent_survey import move_pattern
from parquet_z_3344_paired_anchors import save
from parquet_z_3443_earlier import explicit_maps
from parquet_z_skew_recipes import bits
from parquet_z_single_quad_marks import host
from parquet_z_trivalent_totals import OUT, add_seats, read
from parquet_rim10_known_maps import rebuilt_core


@cache
def ring_ids():
    ids = {}
    for belt in read('parquet-c10-belts.json')['belts']:
        ring = tuple(map(tuple,belt['sectors']))
        for i in range(10):
            for sign in (-1,1):
                assert ids.setdefault(move_pattern(ring,i,sign),belt['id']) == belt['id']
    return ids


def physical_fans(faces, base):
    # Trace the vertex fan from its incoming seed edge to its outgoing one.
    # Unoriented edge incidence also works with independently oriented facets.
    transitions = defaultdict(dict)
    for i,(r,w) in enumerate(faces):
        for j,v in enumerate(r):
            a,b=r[j-1],r[(j+1)%len(r)]
            transitions[v].setdefault(a,[]).append((i,b,w[j]))
            transitions[v].setdefault(b,[]).append((i,a,w[j]))
    for f,(r,w) in enumerate(faces):
        if tuple(w)!=base:
            continue
        sectors=[]
        for j,v in enumerate(r):
            last,enter=f,r[j-1]
            angles=[]
            while enter!=r[(j+1)%len(r)]:
                options=transitions[v][enter]
                assert len(options)==2
                last,enter,label=next(row for row in options if row[0]!=last)
                angles.append(label)
                assert len(angles)<=4
            sectors.append(tuple(angles))
        yield f, tuple(sectors)


def physical_belts(faces):
    for f, fans in physical_fans(faces, BASE):
        yield f,ring_ids()[fans]


def inventory_key(faces):
    words = Counter('mixed' if len(set(w))>1 else str(len(w)) for _,w in faces)
    return tuple(sorted(words.items()))


@cache
def standard_maps():
    """All four standard-family members within the pass-10 face alphabet."""
    from parquet_z_3344_controls import single_clip
    from parquet_z_five_skew import clipped_antiprism
    bottom,top = tuple(range(10)),tuple(range(10,20))
    bases = [(bottom,BASE),(top,BASE)]
    prism,antiprism = list(bases),list(bases)
    for i in range(10):
        j=(i+1)%10
        prism.append(((bottom[i],bottom[j],top[j],top[i]),(4,)*4))
        antiprism.extend([((bottom[i],bottom[j],top[i]),(3,)*3),
                          ((top[i],top[j],bottom[j]),(3,)*3)])
    examples = {'decagonal prism':prism,'decagonal antiprism':antiprism,
                'singly clipped pentagonal antiprism':single_clip(5),
                'doubly clipped pentagonal antiprism':clipped_antiprism(10)[1]}
    types = {inventory_key(fs):(name,code(fs)) for name,fs in examples.items()}
    assert len(types)==len({k for name,k in types.values()})==4
    return types


def nonfamily(faces):
    if not any(tuple(w)==BASE for _,w in faces) or any(tuple(w) not in ALLOWED for _,w in faces):
        return False
    candidate = standard_maps().get(inventory_key(faces))
    return candidate is None or code(faces)!=candidate[1]


def explicit_sources():
    for name,title,rings,_ in references():
        yield {'kind':'regular-faced','name':name,'title':title}, [(r,(len(r),)*len(r)) for r in rings]
    for k,(source,faces) in explicit_maps().items():
        yield {'kind':'closed map','name':source,'key':k},faces
    for path, field in [('parquet-z-3344-direct.json.gz','models'),
                        ('parquet-z-3444-types.json.gz','new_models')]:
        for k,r in read(path)[field].items():
            yield dict(kind='coordinate archive',path=path,key=k),r['faces']
    path='parquet-c10-pent.json'
    for k,r in read(path)['rectangle_pentagon']['models'].items():
        yield dict(kind='coordinate archive',path=path,key=k),r['faces']
    path='parquet-c20-direct-caps.json'
    for layer in read(path)['rows']:
        for k,r in layer['realized'].items():
            yield dict(kind='coordinate archive',path=path,marked=k),r['faces']
    collars=read('parquet-c10-collar.json')
    for r in collars['rectangle_belt']['models']+[collars['triangle_hexagon_belt']['example']]:
        yield dict(kind='decagon collar',key=r['type']),r['faces']


def register(source,faces,witnesses):
    if not nonfamily(faces):
        return
    for f,belt in physical_belts(faces):
        if belt not in witnesses:
            assert (f,belt) in physical_belts([(r[::-1],w[::-1]) for r,w in faces])
            witnesses[belt]=dict(source=source,type=code(faces),marked_face=f,faces=faces)


def dodecahedral_examples(witnesses):
    inventory, around, _, pairs=host()
    for block_index,block in enumerate(inventory['blocks']):
        deep=set(block['collapsed'])
        for mask in block['bevel_masks']:
            core=rebuilt_core(around,deep,{pairs[j] for j in bits(mask)})
            faces=add_seats(core,block['whole_cupolas'],block['cut_cupolas'])
            source=dict(kind='dodecahedral construction',block=block_index,bevel_mask=mask,
                        collapsed=sorted(deep),whole_cupolas=block['whole_cupolas'],
                        cut_cupolas=block['cut_cupolas'])
            register(source,faces,witnesses)


def verify_witnesses(witnesses):
    from flint import ctx
    from parquet_decagon_333_closures import verified_code
    from parquet_pass_b_tri_dodecahedral import PHASE
    from parquet_rim10_family_geometry import angles_for
    from parquet_sixty_q27_exact_read import read_exact
    from parquet_sixty_trivalent_sweep import fingerprint
    from parquet_z_3344_dodecahedra import geometry

    coordinates = [read('parquet-c10-pent.json')['rectangle_pentagon']['models'],
                   read('parquet-z-3344-direct.json.gz')['models'],
                   read('parquet-z-skew-closures.json.gz')['types']]
    inventory = host()[0]
    special = read('parquet-z-skew-special-parents.json')['types']
    passed = {}
    with ctx.workprec(192):
        for belt,entry in witnesses.items():
            fs,key,source = entry['faces'],entry['type'],entry['source']
            assert code(fs)==key and nonfamily(fs)
            assert (entry['marked_face'],int(belt)) in physical_belts(fs)
            if key not in passed:
                if source['kind']=='regular-faced':
                    method = 'regular-faced reference incidence'
                elif (coords := next((rows[key] for rows in coordinates if key in rows),None)):
                    vs = coords['vertices']
                    pts = [tuple(read_exact(x) for x in v['xyz']) for v in vs]
                    ix = {v['id']:j for j,v in enumerate(vs)}
                    faces = [(tuple(ix[v] for v in r),w) for r,w in coords['faces']]
                    assert fingerprint(verified_code(pts,faces,angles_for(faces)))==key
                    method = 'verified coordinates, all corners and strict supports'
                elif source['kind']=='dodecahedral construction':
                    block=inventory['blocks'][source['block']]
                    assert geometry(block,source['bevel_mask'],(),())==key
                    method = 'rebuilt coordinates, all corners and strict supports'
                else:
                    row=special[key]
                    selected={tuple(e) for e in row['first_selected']}
                    mask=sum(1<<j for j,e in enumerate(inventory['host_edges']) if tuple(e) in selected)
                    block=dict(collapsed=row['first_deep'],whole_cupolas=(),cut_cupolas=())
                    assert geometry(block,mask,[0],[1+PHASE.index(row['phase'])])==key
                    method = 'rebuilt modified center, all corners and strict supports'
                passed[key]=method
            entry['verification'] = passed[key]
    return len(passed)


def census():
    witnesses={}
    for source,faces in explicit_sources():
        register(source,faces,witnesses)
    print('Explicit:',sorted(witnesses),flush=True)
    dodecahedral_examples(witnesses)
    print('With dodecahedral constructions:',sorted(witnesses),flush=True)
    verified=verify_witnesses(witnesses)
    return dict(distinct_witness_models=verified,seed=BASE,scope='Existence witnesses outside the four standard families',
                count=len(witnesses),witnesses=witnesses)


if __name__=='__main__':
    result=census()
    save(OUT/'parquet-c10-witnesses.json',result)
