"""Index the 53 types of Cycles, Prisms, and Antiprisms by rectangle state.

Run with python3.10 research/parquet_cycles_index.py after generating the
companion cycle-mesh and prism-graph-mesh packs. The default destination is
tmp/cycles-index.json. Mesh vertices and faces retain their original order.

The graph names the pentagons of a completed template. All become tips in
these five rows. The only remaining data are the states of those rectangles
with at least one corner on one of the pentagons. At such a site one finds
the rectangle F, a tip T, or a ridge between opposite neighbors X or Y.
Permutations act on the full angle-labelled map, including reflections.
"""
import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from itertools import permutations, product
from pathlib import Path

from parquet_pass_b_saturated_parents import CoreTopology, unsaturate, remove_caps, normalize
from parquet_pass_b_vertex_parents import raw_map
from parquet_sixty_q27_core_geometry_control import dart_alignment
from parquet_sixty_trivalent_sweep import DATA, fingerprint
from parquet_wheel_explorer_index import contacts, identify, permutations as symmetries

SRC = DATA/'parquet-atlas-remainder'
TMP = DATA.parent/'tmp'
COUNTS = [2,20,1,3,2,3,3,3,1,10,2,3]
# First letter names the first corner. Dashes denote no pentagon at a corner.
# In the prism P,Q,R follow the first triangle ABC in order.
ORDER = {2:['ABCD','AB--','CD--'],3:['ABC-','BCD-','CDA-','DAB-'],9:[],
         10:['ABED','BCFE','CADF'],11:['ABED'],12:['ABCD','EFGH']}


def rows(name):
    with (SRC/(name+'.csv')).open() as stream:
        return [r for r in csv.DictReader(stream) if 18<=int(r['shape'])<=22]


def template(code, number, shape, graph):
    t = CoreTopology(code)
    edges = [list(map(int,e)) for e in graph['edges'].split()]
    pairs = set(contacts(t))
    nodes = next(p for p in permutations(sorted(t.pentagons))
                 if {tuple(sorted((p[a],p[b]))) for a,b in edges} == pairs)
    labels = 'ABCDEFGH'[:len(nodes)]
    assert set(sum(edges,[]))==set(range(len(nodes)))
    index = {s[0]:j for j,s in enumerate(t.stars)}
    points_at = {pair:index[v] for pair,v in zip(contacts(t),t.optional,strict=True)}
    points = [points_at[tuple(sorted((nodes[a],nodes[b])))] for a,b in edges]
    assert len(points)==len(t.optional)
    faces = [[[index[t.vid[d]] for d in f],[t.label[d] for d in f]] for f in t.faces]
    sites = {}
    order = ORDER.get(number,['ABCD'])
    for i,(vertices,angles) in enumerate(faces):
        if angles!=[4]*4:
            continue
        corners = []
        for v in vertices:
            ps = {t.fid[d] for d in t.stars[v]} & t.pentagons
            assert len(ps)<=1
            corners.append(labels[nodes.index(next(iter(ps)))] if ps else '-')
        if set(corners)=={'-'}:
            continue
        for j in range(4):
            for step in [1,-1]:
                idx = [(j+k*step)%4 for k in range(4)]
                word = ''.join(corners[k] for k in idx)
                if word in order:
                    assert word not in sites
                    sides = [t.fid[t.twin[t.faces[i][k if step==1 else k-1]]] for k in idx]
                    sites[word] = dict(face=i,around=word,sides=sides,vertices=[vertices[k] for k in idx])
    assert set(sites)==set(order)
    return dict(number=number,shape=shape,id=fingerprint(code),labels=labels,edges=edges,
                points=points,nodes=nodes,faces=faces,sites=[sites[key] for key in order],
                symmetry=len(list(symmetries(t))))


def follow(template_code, steps):
    """Transport the facet IDs along the exact stored inverse operations."""
    code = template_code
    t = CoreTopology(code)
    surviving = list(range(len(t.faces)))
    ridges = set()
    assert 1<=len(steps)<=2
    for j,step in enumerate(steps):
        parent = code
        code = unsaturate(parent,step['open_pairs'])
        code,_ = remove_caps(CoreTopology(code),step['remove_cap_faces'])
        assert normalize(code)[0]==parent
        t = CoreTopology(code)
        fs,vs = identify(t,code,parent)
        assert sorted(fs)==list(range(len(surviving)))
        restored = {surviving[k]:v for k,v in zip(fs[len(t.faces):],vs,strict=True)}
        surviving = [surviving[k] for k in fs[:len(t.faces)]]
        if j==0 and len(steps)==2:
            ridges = set(restored)
            assert all(sum(t.vid[d]==v for d in t.vid)==4 for v in restored.values())
    assert not t.optional and not t.pentagons
    assert sorted(surviving+list(restored)+list(ridges))==list(range(len(CoreTopology(template_code).faces)))
    return code,surviving,restored,ridges


def align(mesh,code):
    """Alignment preserves the mesh IDs even when the stored witness is reflected."""
    raw,starts = raw_map(list(zip(mesh['faces'],mesh['angles'],strict=True)))
    m,_ = dart_alignment(raw,code)
    t = CoreTopology(code)
    vm = {t.vid[m[d]]:v for d,v in enumerate(starts)}
    fm = [t.fid[m[f[0]]] for f in CoreTopology(raw).faces]
    assert sorted(fm)==list(range(len(t.faces)))
    assert sorted(vm.values())==list(range(len(mesh['vertices'])))
    assert all(vm[t.vid[m[d]]]==v for d,v in enumerate(starts))
    return vm,fm


def pattern_key(pattern):
    return sum(c!='F' for c in pattern),tuple('TXYF'.index(c) for c in pattern)


def placement(info, mesh, faces, tips, ridges):
    """Check each position against the actual corner/edge IDs of the solid."""
    fv = {f:set(v) for f,v in zip(faces,mesh['faces'],strict=True)}
    adjacent = set()
    for face in mesh['faces']:
        adjacent.update(tuple(sorted((a,b))) for a,b in zip(face,face[1:]+face[:1]))
    def incident(v):
        return {k for k,vs in fv.items() if v in vs}
    vs = [tips[q] for q in info['nodes']]
    assert all(len(incident(v))==5 for v in vs)
    assert set(tuple(sorted((a,b))) for a,b in info['edges'])=={
        (i,j) for i,a in enumerate(vs) for j,b in enumerate(vs) if i<j and tuple(sorted((a,b))) in adjacent}
    sites = []
    pattern = ''
    for site in info['sites']:
        f = site['face']
        sides = site['sides']
        if f in fv:
            assert mesh['angles'][faces.index(f)]==[4]*4
            pts = []
            for j,k in enumerate(sides):
                p, = fv[f] & fv[k] & fv[sides[j-1]]
                pts.append(p)
            assert set(pts)==fv[f]
            pattern += 'F'
        elif f in tips:
            pts = [tips[f]]
            assert incident(pts[0])==set(sides)
            pattern += 'T'
        else:
            assert f in ridges
            axes = [fv[sides[j]] & fv[sides[j+2]] for j in range(2)]
            assert sorted(map(len,axes))==[0,2]
            j = 0 if axes[0] else 1
            pts = sorted(axes[j])
            assert tuple(pts) in adjacent
            assert all(len(incident(p))==3 for p in pts)
            pattern += 'XY'[j]
        sites.append(pts)
    assert set(ridges)|set(tips)==set(info['nodes'])|{s['face'] for s,k in zip(info['sites'],pattern) if k!='F'}
    return pattern,dict(faces=faces,tips=vs,sites=sites)


def member(info,template_code,steps,mesh,source):
    code,fs,rs,hs = follow(template_code,steps)
    assert fingerprint(code)==source['uid']==source['core']
    vm,fm = align(mesh,code)
    orbit = {}
    for g in symmetries(CoreTopology(template_code)):
        key,mapping = placement(info,mesh,[g[fs[i]] for i in fm],
                                {g[f]:vm[v] for f,v in rs.items()},{g[f] for f in hs})
        orbit.setdefault(key,mapping)
    keys = sorted(orbit,key=pattern_key)
    assert info['symmetry']%len(keys)==0
    return dict(id=source['uid'],template=info['number'],shape=info['shape'],sector=source['sector'],
                pattern=keys[0],equivalent=keys,mapping=orbit[keys[0]])


def admissible(number):
    """All labelled site words, before the full template symmetry quotient."""
    if number in (1,5):
        return set('FT')
    if number==2:
        # Q and R flank opposite sides of P. Their non-flat states agree.
        # A central tip or X ridge only allows X ridges on either flank.
        return {p+q+r for p,q,r in product('FTXY',repeat=3)
                if len({q,r}-{'F'})<=1 and (p in 'FY' or {q,r}<=set('FX'))}
    if number==3:
        return {'TTTT'}
    if number in (4,6,7,8):
        return set('FTXY')
    if number==9:
        return {''}
    if number==10:
        return {''.join(w) for w in product('FTXY',repeat=3) if len(set(w)-{'F'})<=1}
    if number==11:
        return set('FY')
    assert number==12
    return {''.join(w) for w in product('FT',repeat=2)}


def construct(info,code,word):
    """Build directly from the template and word, independent of the archive recipe."""
    t = CoreTopology(code)
    selected = list(info['nodes'])+[site['face'] for site,k in zip(info['sites'],word,strict=True)
                                    if k!='F']
    # Replace all selected pentagons and rectangles by tips in one step.
    body,_ = remove_caps(t,selected)
    if not set(word)&{'X','Y'}:
        return body
    # The marked fourfold tips split into edges. Identify their incident faces
    # by re-capping and undoing any symmetry chosen by canonical labelling.
    b = CoreTopology(body)
    fs,vs = identify(b,body,code)
    n = len(b.faces)
    g = next(g for g in symmetries(t) if {g[k] for k in fs[n:]}==set(selected))
    labels = [g[k] for k in fs]
    tips = dict(zip(labels[n:],vs,strict=True))
    stars = {s[0]:s for s in b.stars}
    pairs = []
    for site,k in zip(info['sites'],word,strict=True):
        if k not in 'XY':
            continue
        star = stars[tips[site['face']]]
        opposite = site['sides']['XY'.index(k)::2]
        pairs.append([d for d in star if labels[b.fid[d]] in opposite])
        assert len(pairs[-1])==2
    return unsaturate(body,pairs)


def build():
    archive = json.load(gzip.open(SRC/'templates-and-inverses.json.gz','rt'))
    later = {r['uid']:r for r in rows('later-cases')}
    shape = {int(r['shape']):r for r in rows('contact-shapes')}
    meshes = {}
    for name in ['cycle-mesh','prism-graph-mesh']:
        data = json.loads((TMP/(name+'.json')).read_text())
        assert not meshes.keys() & data.keys()
        meshes.update(data)
    assert set(meshes)==set(later) and len(meshes)==53
    groups = defaultdict(list)
    for r in rows('ordinary-cores'):
        assert int(r['original_contacts'])==int(later[r['core']]['opened_sites'])==0
        assert int(r['types'])==1
        groups[int(r['shape']),r['template']].append(r)
    assert len(groups)==12
    templates,types = [],[]
    for n,((sh,tid),records) in enumerate(sorted(groups.items()),1):
        code = tuple(map(tuple,archive['templates'][tid]))
        info = template(code,n,sh,shape[sh])
        assert info['id']==tid
        batch,seen = [],set()
        for row in records:
            uid = row['core']
            k,steps = archive['from_template_to_core'][uid]
            assert k==tid==later[uid]['template'] and sh==int(later[uid]['shape'])
            item = member(info,code,steps,meshes[uid],later[uid])
            assert not seen.intersection(item['equivalent'])
            seen.update(item['equivalent'])
            batch.append(item)
        assert seen==admissible(n)
        for item in batch:
            for word in item['equivalent']:
                assert fingerprint(construct(info,code,word))==item['id']
        batch.sort(key=lambda r:pattern_key(r['pattern']))
        assert len(batch)==COUNTS[n-1]
        info.update(count=len(batch),first=len(types)+1)
        templates.append(info)
        for item in batch:
            item['n']=len(types)+1
            types.append(item)
        print(n,sh,info['first'],len(batch),len(seen),[r['pattern'] for r in batch])
    assert len(types)==len({r['id'] for r in types})==53
    assert sum(len(r['equivalent']) for r in types)==78
    assert Counter(t['shape'] for t in types)=={s:int(row['types']) for s,row in shape.items()}
    return dict(templates=templates,types=types)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--out',type=Path,default=TMP/'cycles-index.json')
    args = cli.parse_args()
    args.out.write_text(json.dumps(build(),separators=(',',':'),allow_nan=False))
