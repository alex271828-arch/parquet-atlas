"""Tabulate the finite census after the five Atlas families, up to reflection.

Run python3.10 research/parquet_atlas_remainder.py from the project directory.
Reads existing census certificates. Compares the full maps under reversible
normalization, independently checks a fivefold-only rule for the graph, and
verifies proposed integer supporting planes for the box and reflected families.
"""
from collections import Counter, defaultdict
from itertools import permutations
import csv
import gzip
import json
from zipfile import ZipFile

from igraph import Graph
from parquet_construction_roots import OUT, B, SMALL_FACES, cut_antiprism, map_code, fingerprint
from parquet_dodecahedron_without_decagons import decagon_free_dodecahedra
from parquet_pass_b_saturated_parents import normalize
from parquet_pass_b_vertex_parents import CoreTopology, clip
from parquet_sixty_q27_contract_maps import contract
from parquet_pass_b_small_caps import parents, prism_roofs
import parquet_pass_b_empty_box_corners as box
import parquet_pass_b_small_frames as ref

DEST = OUT/'parquet-atlas-remainder'

def read(f):
    with (gzip.open if f.endswith('gz') else open)(OUT/f,'rt') as x:
        return json.load(x)
def maps(n):
    with gzip.open(OUT/f'parquet-pass-{n}-maps.jsonl.gz','rt') as x:
        if n==10:
            next(x)
        yield from map(json.loads,x)

def decode(code):
    labels,s,t=map(list, zip(*code))
    owners={}
    for i in range(len(labels)):
        d=i
        while d not in owners:
            owners[d]=i
            d=s[t[d]]
    seen=set()
    fs=[]
    for i in range(len(labels)):
        if i in seen:
            continue
        d=i
        vs=[]
        ws=[]
        while d not in seen:
            seen.add(d)
            vs.append(owners[d])
            ws.append(labels[d])
            d=s[d]
        fs.append((vs,ws))
    return fs

def describe(fs,n):
    """Check the wall criterion and the degree profiles on the largest rims."""
    degree=Counter(x for r,w in fs for x in r)
    walls={(u,v):w[j:]+w[:j] for f,w in fs for j,(u,v) in enumerate(zip(f,f[1:]+f[:1]))}
    crowns=[]
    profiles=[]
    for f,w in fs:
        m=len(f)
        if m==n:
            profiles.append(sum(degree[i]==4 for i in f))
        if m not in (6,8,10) or w!=[m]*m or any(degree[i]!=3 for i in f):
            continue
        # Read the neighboring face from the crown edge in reverse.
        ring=[walls[v,u] for u,v in zip(f,f[1:]+f[:1])]
        R=[4]*4
        Z=[6,6,3,3]
        if ring==[R,Z]*(m//2) or ring==[Z,R]*(m//2):
            crowns.append(m)
    assert len(set(crowns))<=1
    return crowns,min(profiles)

def later():
    small=read('parquet-host-decoder/icosahedron-without-trapezoids.json')['types']
    ico={r['id'] for r in read('parquet-core-seed-search/icosahedral-cuts.json')['types'] if r['midpoint_type']}
    dodec=set(decagon_free_dodecahedra())|{k for k,r in small.items() if 'dodecahedral' in r['catalogue']}
    late=read('parquet-construction-roots.json.gz')['types']
    bevel={r['core'] for r in read('parquet-beveled-icosahedral-crosswalk.json') if r['sector']}
    rem0={k:r for k,r in late.items() if r['family']=='unmatched' and k not in dodec and r['core'] not in ico}
    rem={k:r for k,r in rem0.items() if r['core'] not in bevel}
    assert len(rem0)==983 and rem0.keys()-rem.keys()==bevel and len(rem)==966
    assert Counter(Counter(r['core'] for r in rem.values()).values())=={1:888,2:39}
    host=read('parquet-host-decoder/icosahedron-archive-membership.json.gz')['map_witnesses']
    p=read('parquet-core-seed-search/site-cover-pentagons.json.gz')
    q=read('parquet-core-seed-search/site-cover-pentagon-free.json.gz')
    g={k:p['labeled_core_embeddings'][r[-1]][0] for k,r in p['map_encodings'].items()}
    g.update({r['id']:r['host'] for r in q['maps']})
    ico_host=read('parquet-host-decoder/icosahedron-archive-membership.json.gz')['host_graph6']
    z=read('parquet-small-z-4455-search/pass-z-final/pass-z-catalogue.json.gz')['types']
    records={}
    for k,v in rem.items():
        records[k]={'uid':k,'sector':v['sector'],'core':v['core'],'opened_sites':v['opened_sites'],
                    'group':'','subgroup':'','equiangular_pentagons':'','crown_size':'','crowns':0,
                    'min_quadrivalent_on_largest_face':'','host_graph6':'','catalogue':'','cube_construction':''}
    for k,r in records.items():
        if r['sector'] in ('C5','C4','A','C3','Z'):
            r['group']='Five allowed face shapes'
            r['host_graph6']=ico_host if host[k] else g[k]
            if k in z:
                r['subgroup']='Trapezoids on icosahedral host' if host[k] else 'Trapezoids on other hosts'
                r['equiangular_pentagons']=z[k]['pentagons']
            else:
                r['subgroup']='Unit-edge triangle merges' if 'A' in small[k]['faces'] else 'Regular-faced'
                r['catalogue']=', '.join(small[k]['catalogue'])
                r['equiangular_pentagons']=small[k]['faces'].get('P',0)
    remaining={}
    for n,word in [(6,'id'),(8,'type'),(10,'key')]:
        for v in maps(n):
            k=v[word]
            if k in rem:
                remaining[k]=decode(v['darts']) if n==10 else v['faces']
                r=records[k]
                if n==8:
                    r['cube_construction']=int('cube construction' in v['origins'])
                elif n==10:
                    r['catalogue']=v['family']
    for n in (20,16,12):
        caps=read(f'parquet-c{n}-direct-caps.json')
        if n==20:
            for row in caps['rows']:
                for model in row['realized'].values():
                    if model['closed'] in rem:
                        rim_face,*cap=model['faces']
                        remaining[model['closed']]=cut_antiprism(cap,rim_face[0])
        else:
            for k,model in caps['models'].items():
                if k in rem:
                    remaining[k]=model['faces']
        for v in read(f'parquet-pass-{n}.json')['types']:
            if v['type'] in rem:
                records[v['type']]['catalogue']=v.get('cap') or v['construction']
    for k,faces in remaining.items():
        code=map_code(faces,None)
        assert fingerprint(code)==k
        fs=decode(code)
        r=records[k]
        assert not r['group']
        n=int(r['sector'][1:])
        r['equiangular_pentagons']=sum(w==[5]*5 for f,w in fs)
        caps,val=describe(fs,n)
        r['min_quadrivalent_on_largest_face']=val
        if caps:
            r['crown_size']=caps[0]
            r['crowns']=len(caps)
            r['group']='Cut cupolas'
            r['subgroup']={6:'Triangular',8:'Square',10:'Pentagonal'}[caps[0]]
        elif r['cube_construction']:
            r['group']='Other cube decorations'
        elif n in (6,8):
            r['group']='Other hexagonal types' if n==6 else 'Other octagonal types'
            r['subgroup']=f'Minimum of {val} quadrivalent vertices'
        elif n==10:
            r['group']='Other decagonal belts'
            r['subgroup']='PV' if r['catalogue']=='PV' else 'Uniform'
        else:
            r['group']='Other large collars'
            r['subgroup']=r['catalogue']
    assert Counter(r['group'] for r in records.values())=={'Five allowed face shapes':555,'Other hexagonal types':196,'Cut cupolas':139,'Other cube decorations':48,'Other decagonal belts':14,'Other octagonal types':10,'Other large collars':4}

    # Compare every later map and its ordinary contraction against the register.
    for k,r in z.items():
        if k in rem:
            remaining[k]=r['faces']
    with ZipFile(SMALL_FACES) as archive:
        for part in ('pentagons','pfree'):
            with archive.open(f'ports/{part}.jsonl.gz') as raw, gzip.GzipFile(fileobj=raw) as stream:
                for line in stream:
                    r=json.loads(line)
                    if r['id'] in rem:
                        remaining[r['id']]=r['faces']
    assert remaining.keys()==rem.keys()
    codes={}
    for k,fs in remaining.items():
        c=map_code(fs,None)
        assert fingerprint(c)==k
        p,m=contract(c)
        uid=fingerprint(p)
        assert uid==rem[k]['core'] and m==rem[k]['opened_sites']
        assert codes.setdefault(uid,p)==p
    return records,codes

def graph(code):
    t = CoreTopology(code)
    v = {i:j for j,i in enumerate(sorted({i for both in t.optional.values() for _,i in both}))}
    g = Graph(len(v), [tuple(v[i] for _,i in both) for both in t.optional.values()])
    assert g.is_simple()
    q = g.permute_vertices(g.canonical_permutation())
    return tuple(sorted(q.get_edgelist()))


def complete(code):
    t = CoreTopology(code)
    tips = [s[0] for s in t.stars if len(s) == 5 and all(t.label[d] == 3 for d in s)]
    if not tips:
        return code
    return contract(clip(code, dict(tips=tips,contacts=[])))[0]


def witness(t,level):
    if set(t.label)-{3,4,6}:return
    rect=[all(t.label[d]==4 for d in face) for face in t.faces]
    module=box if level==0 else ref
    dirs=[box.NORMALS,ref.DIRECTIONS[:ref.SMALL],ref.DIRECTIONS][level]
    low=8 if not level else len(ref.DIAGONAL)
    if sum(rect)>len(dirs)-low or rect.count(False)>low:return
    diag_mask=(1<<low)-1
    dom=[((1<<len(dirs))-1)^diag_mask if r else diag_mask for r in rect]
    if False in rect:
        i=rect.index(False)
        if not level:dom[i]=1<<dirs.index((1,1,1))
        else:
            unseen=set(ref.DIAGONAL)
            dom[i]=0
            while unseen:
                n=min(unseen)
                dom[i]|=1<<dirs.index(n)
                unseen-={tuple(s*x for x in p) for m in (n,ref.reflect(n)) for p in permutations(m) for s in (-1,1)}
    for ns in box.assignments(dom,box.obligations(t),ref.restrict if level else box.restricted):
        hs=box.find_supports(t,ns,dirs)
        assert all(module.turn(ns[a],ns[b],ns[c])==k for a,b,c,k in box.obligations(t))
        box.verify_supports(t,[dirs[n] for n in ns],hs)
        return [level,ns,hs]


# Drawings and the graph classifier use exactly the same numbered vertices.
# The two top vertices of a diamond are 0,1 at left and right, 2,3 in the middle.
SHAPES = [
    ('Wheel','Pentagonal wheel','01 12 23 34 40 05 15 25 35 45'),
    ('Wheel','Wheel with an extra triangle on a rim edge','01 12 23 34 40 05 15 25 35 45 06 16'),
    ('Two diamonds','Two disjoint diamonds','02 03 12 13 23 46 47 56 57 67'),
    ('One diamond','Diamond','02 03 12 13 23'),
    ('One diamond','Diamond and a separate edge','02 03 12 13 23 45'),
    ('One diamond','Diamond with a leaf on each tip','02 03 12 13 23 04 15'),
    ('One diamond','Diamond with a leaf on one tip','02 03 12 13 23 04'),
    ('Paths','Path on four vertices','01 12 23'),
    ('Paths','Single edge','01'),
    ('Paths','Two disjoint edges','01 23'),
    ('Paths','Path on three vertices','01 12'),
    ('Paths','Path on five vertices','01 12 23 34'),
    ('Paths','Separate edge and three-vertex path','01 23 34'),
    ('Triangle','Triangle with a leaf','01 12 20 03'),
    ('Triangle','Triangle with leaves at two vertices','01 12 20 03 14'),
    ('Triangle','Triangle with a two-edge tail','01 12 20 03 34'),
    ('Triangle','Triangle','01 12 20'),
    ('Cycles','Four-cycle','01 12 23 30'),
    ('Cycles','Eight-cycle','01 12 23 34 45 56 67 70'),
    ('Prism or antiprism','Triangular prism','01 12 20 34 45 53 03 14 25'),
    ('Prism or antiprism','Triangular prism minus one lateral edge','01 12 20 34 45 53 03 14'),
    ('Prism or antiprism','Square antiprism','01 12 23 30 45 56 67 74 04 15 26 37 05 16 27 34'),
    ('Empty','No pentagon contacts','')
]


def index_graphs():
    result={}
    for i,(_,name,es) in enumerate(SHAPES,1):
        g=Graph(edges=[tuple(map(int,e)) for e in es.split()])
        key=tuple(sorted(g.permute_vertices(g.canonical_permutation()).get_edgelist()))
        assert key not in result and g.is_simple()
        result[key]=i
    return result


def export(name,rows):
    with (DEST/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def early_cases():
    chapter=read('parquet-construction-tree.json')['tree']['children'][4]
    groups={r['label']:r for r in chapter['children']}
    result=[]
    for sector,total in chapter['by_pass'].items():
        row={'pass':sector}
        for label,r in groups.items():
            row[label]=r['by_pass'].get(sector,0)
        assert sum(list(row.values())[1:])==total
        result.append(dict(row,types=total))
    assert len(result)==16 and sum(r['types'] for r in result)==155
    export('early-passes',result)


def empty_group(uid,c,archive,witnesses,extras,roofs):
    t=CoreTopology(c)
    if uid in witnesses:
        level,ns,hs=witnesses[uid]
        if level:
            assert ref.check_map(t,uid,{uid:[ns,hs]},ref.SMALL if level==1 else len(ref.DIRECTIONS),False)
        else:
            box.verify(t,ns,hs)
    else:
        for level in range(3):
            answer=witness(t,level)
            if answer:
                extras[uid]=answer
                break
        else:level=None
    if level is not None:
        return ['Box with diagonal cuts','Two reflected cubic frames','Reflected frames plus equatorial planes'][level]
    fs=decode(c)
    n=max(len(f) for f in t.faces)
    crowns,_=describe(fs,n)
    if crowns:
        return {6:'Cut triangular cupola',8:'Cut square cupola',10:'Cut pentagonal cupola'}[crowns[0]]
    if n==8:
        if uid in archive and not archive[uid]['cube_construction']:
            return 'Other octagonal belts'
        return 'Decorated cube with optional whole square cupola'
    if n==10:
        return 'Decagonal belts' if uid in archive else 'Flat decagonal base'
    if n>10:
        return 'Large collars and roofs'
    if parents(c):
        return 'Other removable caps or collars'
    if c in roofs:
        return 'Roofed prisms on a B face'
    return 'Other small faces with an equiangular pentagon' if t.pentagons else 'Other small faces without an equiangular pentagon'


def run():
    DEST.mkdir(exist_ok=True)
    early_cases()
    records,codes=later()
    initial={r['core']:r for r in csv.DictReader((OUT/'parquet-remaining-cores.csv').open())
             if r['construction']=='other'}
    assert set(codes).isdisjoint(initial) and len(codes)==927 and len(initial)==3239
    raw=read('parquet-pass-b-union/residual-core-codes.json.gz')
    refdata=read('parquet-pass-b-union/saturated-core-families.json')
    weights=read('parquet-pass-b-union/ordinary-core-union.json')['fibers']
    for k in initial:
        codes[k]=tuple(map(tuple,raw[k]))
        assert int(initial[k]['pass_B'])==weights[k]['types']
    first_pass=defaultdict(Counter)
    for r in read('parquet-construction-roots.json.gz')['types'].values():
        if r['core'] in codes:
            first_pass[r['core']][r['sector']]+=1
    ledger=read('parquet-grand-reconciliation.json')
    sectors=[v['name'] for v in ledger['passes']]
    sectors=sectors[sectors.index('B'):]
    witnesses={u:(0,*v) for u,v in read('parquet-pass-b-union/empty-box-corner-witnesses.json.gz').items()}
    for u,(ns,hs) in read('parquet-pass-b-union/empty-reflected-cube-witnesses.json.gz').items():
        assert u not in witnesses
        witnesses[u]=(1 if max(ns)<ref.SMALL else 2,ns,hs)
    roofs=prism_roofs()
    graphs=index_graphs()
    table,core_rows=[],[]
    templates,routes,extras={},{},{}
    for uid,c in sorted(codes.items()):
        assert fingerprint(c)==uid and contract(c)==(c,0)
        five=complete(c)
        root=c
        route=[]
        for _ in range(4):
            new,inv=normalize(root)  # Reverses the step on the entire labelled map.
            if new==root:break
            route.append(inv)
            root=new
        else:raise AssertionError(uid)
        sid=fingerprint(root)
        if uid in initial:
            assert refdata['core_roots'][uid]==sid
            assert tuple(map(tuple,refdata['root_codes'][sid]))==root
        assert templates.setdefault(sid,root)==root
        routes[uid]=[sid,list(reversed(route))]
        shape=graph(root)
        assert graph(five)==shape
        idx=graphs[shape]
        family,name,_=SHAPES[idx-1]
        orig=graph(c)
        extra=''
        if not shape:
            assert not orig and first_pass[uid].total()<=1
            extra=empty_group(uid,c,records,witnesses,extras,roofs)
        counts=first_pass[uid]
        if uid in initial:
            assert counts.total()==int(initial[uid]['later'])
            counts['B']=int(initial[uid]['pass_B'])
            assert counts.total()==int(initial[uid]['types'])
        assert counts.total() and counts.keys()<=set(sectors)
        if not shape:assert counts.total()==1
        core_rows.append(dict(group=family,shape=idx,diagram=name,empty_subgroup=extra,
             types=counts.total(),core=uid,template=sid,steps=len(route),
             direct_fivefold_completion=fingerprint(five),original_contacts=len(orig),
             template_contacts=len(shape),**{s:counts[s] for s in sectors}))
    assert len(templates)==1024 and len(core_rows)==4166
    assert sum(r['types'] for r in core_rows)==55987
    assert sum(r['types'] for r in core_rows if r['core'] in initial)==55021
    assert len(extras)==208
    for i,(family,name,edges) in enumerate(SHAPES,1):
        a=[r for r in core_rows if r['shape']==i]
        assert a
        table.append(dict(group=family,shape=i,diagram=name,
            templates=len({r['template'] for r in a}),cores=len(a),types=sum(r['types'] for r in a),
            from_B_cores=sum(r['types'] for r in a if r['core'] in initial),
            from_other_cores=sum(r['types'] for r in a if r['core'] not in initial),edges=edges,
            **{s:sum(r[s] for r in a) for s in sectors}))
    assert sum(r['templates'] for r in table)==1024
    assert 55987+155+sum([22965305,17463561,10378824,1361433,1094453])==ledger['grand_total']
    by_core={r['core']:r for r in core_rows}
    for r in records.values():
        r.update(shape=by_core[r['core']]['shape'],template=by_core[r['core']]['template'])
    export('contact-shapes',table)
    export('ordinary-cores',sorted(core_rows,key=lambda r:(r['shape'],r['template'],r['core'])))
    export('later-cases',sorted(records.values(),key=lambda r:(r['group'],r['shape'],r['uid'])))
    data=dict(templates=templates,from_template_to_core=routes,later_support_witnesses=extras)
    packed=json.dumps(data,separators=(',',':'),sort_keys=True).encode()
    (DEST/'templates-and-inverses.json.gz').write_bytes(gzip.compress(packed,mtime=0))
    print('Rounds',Counter(r['steps'] for r in core_rows))
    print('Contact-free',Counter(r['empty_subgroup'] for r in core_rows if r['empty_subgroup']))
    print('Passes', {s:sum(r[s] for r in table) for s in sectors})
    print('Templates, cores, types',len(templates),len(core_rows),sum(r['types'] for r in core_rows)+155)


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    run()
