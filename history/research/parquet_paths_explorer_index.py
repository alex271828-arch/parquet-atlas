"""Build and verify the Paths and disjoint paths index and 3D packs.

Run from CRP in this order:

    python3.10 research/parquet_paths_explorer_index.py --forms-only
    python3.10 research/parquet_paths_layout.py
    python3.10 research/parquet_paths_realizations.py
    python3.10 research/parquet_paths_explorer_index.py --check

The register determines the permitted tip placements up to symmetry. For
each resulting core the intrinsic opening rules and the full map stabilizer
determine its opening patterns. Every representative is checked against its
independently assembled angle-labelled map with --check.
"""
import argparse
import csv
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from parquet_diamond_explorer_index import labelled_stars, point_action, reconstruct
from parquet_f_cap_witnesses import oriented_faces
from parquet_pass_b_q9_marks import read_marks
from parquet_pass_b_saturated_parents import CoreTopology
from parquet_paths_realizations import load_cores
from parquet_pass_b_vertex_parents import clip, clipped_faces, raw_map
from parquet_rim10_search_topology import map_code
from parquet_sixty_q27_contract_maps import contract
from parquet_sixty_q27_core_geometry_control import contract_witness, dart_alignment
from parquet_sixty_q27_two_core_audit import expand
from parquet_sixty_trivalent_sweep import DATA, fingerprint
from parquet_wheel_catalogue import entry
from parquet_wheel_explorer_index import contacts, permutations, geometry

EDGES = {8:'AB BC CD', 9:'AB', 10:'AB CD', 11:'AB BC', 12:'AB BC CD DE', 13:'AB BC DE'}
EXPECTED = {8:(68,250,819), 9:(176,273,376), 10:(55,113,230), 11:(20,29,77),
            12:(1,7,40), 13:(12,12,24)}


def compact(obj):
    return json.dumps(obj, separators=(',', ':'), allow_nan=False)


def complete(code, row):
    """Match the old faces and new pentagonal caps to the canonical completion."""
    k = CoreTopology(code)
    tips = [s[0] for s in k.stars if len(s)==5 and all(k.label[d]==3 for d in s)]
    if tips:
        recipe = dict(tips=tips, contacts=[])
        form = contract(clip(code,recipe))[0]
        polygons = oriented_faces(clipped_faces(code,recipe))
        raw, local, _ = contract_witness(polygons)
        align, _ = dart_alignment(raw,form)
        t = CoreTopology(form)
        numbering = [t.fid[align[f[0]]] for f in local.faces]
        assert sorted(numbering)==list(range(len(t.faces)))
    else:
        form = code
        numbering = list(range(len(k.faces)))
    assert fingerprint(form)==row['direct_fivefold_completion']
    faces = numbering[:len(k.faces)]
    caps = numbering[len(k.faces):]
    assert len(tips)==len(caps)
    return form, dict(cid=row['core'], row=row, code=code, k=k, faces=faces, tips=tips, caps=caps)


def path_order(t):
    """Read each path from its lower-numbered endpoint. Longer paths come first."""
    adj = defaultdict(set)
    for a,b in contacts(t):
        adj[a].add(b)
        adj[b].add(a)
    paths = []
    seen = set()
    for a in sorted(adj):
        if len(adj[a])!=1 or a in seen:
            continue
        path = []
        while True:
            path.append(a)
            seen.add(a)
            nxt = adj[a]-seen
            if not nxt:
                break
            a, = nxt
        paths.append(path)
    assert set(adj)==seen
    return sum(sorted(paths,key=lambda p:(-len(p),p)), [])


def index_form(form, records, number):
    t = CoreTopology(form)
    shape, = {int(r['row']['shape']) for r in records}
    template_id, = {r['row']['template'] for r in records}
    group = list(permutations(t))
    paths = path_order(t)
    tip_faces = {g[v] for r in records for v in r['caps'] for g in group}
    extra = sorted(tip_faces-set(paths))
    nodes = paths + extra
    labels = 'ABCDE'[:len(paths)] + 'UVWXYZ'[:len(extra)]
    assert len(labels)==len(nodes) and set(nodes)<=t.pentagons
    vi = {s[0]:i for i,s in enumerate(t.stars)}
    faces = [[[vi[t.vid[d]] for d in f],[t.label[d] for d in f]] for f in t.faces]
    site = {tuple(sorted((nodes.index(i), nodes.index(j)))):vi[v]
            for (i,j),v in zip(contacts(t),t.optional)}
    edges = sorted(site)
    points = [site[e] for e in edges]
    assert len(edges)==len(t.optional)
    assert ' '.join(labels[i]+labels[j] for i,j in edges)==EDGES[shape]
    assert group[0]==list(range(len(faces)))
    eligible = ''.join(a for a,v in zip(labels,nodes) if v in tip_faces)
    return dict(id=fingerprint(form), shape=shape, template=number, template_id=template_id,
                nodes=nodes, labels=labels, edges=edges, points=points, faces=faces,
                group=group, eligible=eligible, cores=[])


def forms():
    records = defaultdict(list)
    for row,code in load_cores():
        form,core = complete(code,row)
        records[form].append(core)
    assert len(records)==332
    def key(form):
        r = records[form][0]['row']
        return int(r['shape']),r['template'],r['direct_fivefold_completion']
    templates = {}
    result = []
    for form in sorted(records,key=key):
        tid = key(form)[1]
        number = templates.setdefault(tid,len(templates)+1)
        f = index_form(form,records[form],number)
        result.append((f, records[form]))
    return result


def mask(items):
    return sum(1 << i for i in items)


def bits(items, m):
    return tuple(x for i,x in enumerate(items) if m >> i & 1)


def sort_key(m):
    return m.bit_count(), bits(range(m.bit_length()),m)


def action(f, g):
    p = [f['nodes'].index(g[i]) for i in f['nodes']]
    edges = [tuple(edge) for edge in f['edges']]
    e = [edges.index(tuple(sorted((p[a],p[b])))) for a,b in edges]
    return p,e


def pack_core(f, core):
    """Choose one tip placement, then one opening pattern per stabilizer orbit."""
    k = core['k']
    cat = entry(core['code'])
    assert cat['sites']==list(k.optional)
    assert len(cat['masks'])==int(core['row']['types'])
    nodes = f['nodes']
    def marked(g):
        return mask(nodes.index(g[x]) for x in core['caps'])
    base = min(f['group'],key=lambda g:sort_key(marked(g)))
    tips = marked(base)
    position = [base[i] for i in core['faces']]
    sites = [f['edges'].index(tuple(sorted(nodes.index(position[i]) for i in pair)))
             for pair in contacts(k)]
    assert sorted(sites)==[i for i,e in enumerate(f['edges']) if not tips & mask(e)]
    def transport(m):
        return mask(bits(sites,m))
    stabilizer = []
    for g in f['group']:
        p,e = action(f,g)
        if mask(bits(p,tips))==tips:
            stabilizer.append(([sites.index(e[i]) for i in sites],g))
    assert {tuple(p) for p,g in stabilizer}==set(map(tuple,cat['group']))
    members = {}
    for i,m in enumerate(cat['masks']):
        def moved(pair):
            return transport(mask(bits(pair[0],m)))
        best = min(stabilizer,key=lambda pair:sort_key(moved(pair)))
        opened = moved(best)
        assert opened not in members
        members[opened] = i, point_action(k,position,best[1])
    patterns = sorted(members,key=sort_key)
    order, point_maps = zip(*(members[m] for m in patterns))
    core.update(base=base, sites=sites, order=list(order), point_maps=point_maps, cat=cat)
    return dict(tips=tips, masks=patterns, positive=list(map(transport,cat['positive'])),
                pairs=[[transport(a),transport(b)] for a,b in cat['pairs']])


def make_index(data, expected=EXPECTED):
    counts = defaultdict(Counter)
    for f,records in data:
        indexed = [(pack_core(f,r),r) for r in records]
        indexed.sort(key=lambda pair:sort_key(pair[0]['tips']))
        f['cores'] = [c for c,r in indexed]
        records[:] = [r for c,r in indexed]
        placements = {}
        for i,c in enumerate(f['cores']):
            for g in f['group']:
                p,e = action(f,g)
                m = mask(bits(p,c['tips']))
                assert placements.setdefault(m,i)==i
        f['full_only'] = 0 not in placements
        if f['full_only']:
            assert list(placements)==[(1<<len(f['nodes']))-1]
        else:
            assert all(m^(1<<i) in placements for m in placements
                       for i in range(m.bit_length()) if m>>i&1)
        f['maximal'] = [''.join(bits(f['labels'],m)) for m in sorted(placements,key=sort_key)
                        if not any(n!=m and n&m==m for n in placements)]
        counts[f['shape']].update(forms=1, cores=len(records),
                                  types=sum(len(c['masks']) for c in f['cores']))
    assert {a:(c['forms'],c['cores'],c['types']) for a,c in counts.items()}==expected
    print('Verified index',dict(counts),flush=True)


def model_pack(f, c, core, metrics, later):
    k = core['k']
    rec = metrics[core['cid']]
    assert rec['masks']==core['cat']['masks']
    xyz = np.asarray(rec['xyz']).reshape(len(c['masks']),len(k.points),3)
    for i,p in zip(core['order'],core['point_maps']):
        xyz[i] = xyz[i,p]
    ids = []
    sectors = Counter()
    for m in rec['masks']:
        faces = expand(k,set(bits(k.optional,m)))
        code = map_code(faces,None)
        uid = fingerprint(code)
        sector = 'B'
        if uid in later:
            row = later.pop(uid)
            assert row['core']==core['cid'] and row['opened_sites']==m.bit_count()
            sector = row['sector']
        assert (sector=='B')==bool(read_marks(code)[2])
        ids.append([m,uid,sector])
        sectors[sector]+=1
    row = core['row']
    assert all(sectors[p]==int(row[p]) for p in list(row)[list(row).index('B'):])
    return geometry(core,f,dict(rec,xyz=xyz),ids)


def make_packs(data, source, dest, *, family='paths', expected=EXPECTED):
    metrics = json.loads(source.read_text())
    assert {c['cid'] for f,records in data for c in records}==metrics.keys()
    with gzip.open(DATA/'parquet-construction-roots.json.gz','rt') as stream:
        later = {k:v for k,v in json.load(stream)['types'].items() if v['core'] in metrics}
    out = dest/family
    out.mkdir(exist_ok=True)
    rows = []
    seen = set()
    sectors = Counter()
    number = 0
    for j,(f,records) in enumerate(data,1):
        models = []
        names = [f['labels'][a]+f['labels'][b] for a,b in f['edges']]
        for c,core in zip(f['cores'],records,strict=True):
            number += 1
            g = model_pack(f,c,core,metrics,later)
            models.append(g)
            tips = ''.join(bits(f['labels'],c['tips']))
            for m,(uid,sector) in zip(c['masks'],g['info'],strict=True):
                assert uid not in seen
                seen.add(uid)
                sectors[sector]+=1
                opened = ' '.join(bits(names,m))
                rows.append([len(rows)+1,f['shape'],f['template'],j,number,tips,opened,g['id'],uid,sector])
        (out/f'{j}.json').write_text(compact(models))
    assert not later and number==sum(c[1] for c in expected.values())
    assert len(seen)==sum(c[2] for c in expected.values())
    with (dest/f'{family}.csv').open('w',newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['index','shape','template','form','core','tips','openings','core_id','type_id','pass'])
        writer.writerows(rows)
    print('Exported',len(seen),'distinct maps by first pass', dict(sectors),flush=True)


def restore_tips(faces, caps):
    """Collapse each marked pentagon, retaining the order of unmarked faces."""
    tips = {v:-1-i for i in caps for v in faces[i][0]}
    assert len(tips)==5*len(caps)
    for i,(ring,angles) in enumerate(faces):
        if i in caps:
            continue
        cycle, word = [], []
        for j,v in enumerate(ring):
            if v in tips:
                if tips.get(ring[j-1])==tips[v]:
                    continue
                k = (j+1)%len(ring)
                assert tips[ring[k]]==tips[v] and angles[j]==angles[k]==6
                cycle.append(tips[v])
                word.append(3)
            else:
                cycle.append(v)
                word.append(angles[j])
        yield cycle,word


def verify(dest, *, family='paths', expected=EXPECTED):
    """Recover all labelled states independently from the exported completed forms."""
    text = (dest/f'{family}-data.js').read_text()
    forms = json.loads(text.removeprefix(f'const {family.capitalize()}Data = ').strip().removesuffix(';'))
    states = {}
    count = 0
    placements = set()
    for j,f in enumerate(forms,1):
        t = CoreTopology(raw_map(f['faces'])[0])
        assert fingerprint(map_code(f['faces'],None))==f['id']
        vertices = {pair:v for pair,v in zip(contacts(t),t.optional)}
        sites = [vertices[tuple(sorted((f['nodes'][a],f['nodes'][b])))] for a,b in f['edges']]
        models = json.loads((dest/family/f'{j}.json').read_text())
        for c,g in zip(f['cores'],models,strict=True):
            assert sorted(v for v,x in g['tips'])==sorted(bits(f['nodes'],c['tips']))
            raw = np.asarray(g['basis'])
            if g['weights']:
                raw = np.asarray(g['weights'])@raw
            coords = raw.reshape(len(c['masks']),-1,3)
            assert np.isfinite(coords).all()
            for m,(uid,sector),xyz in zip(c['masks'],g['info'],coords,strict=True):
                count += 1
                for site,a,b in g['sites']:
                    dist = np.linalg.norm(xyz[a]-xyz[b])
                    assert dist>1e-6 if m>>site&1 else dist<1e-7
                for perm in f['group']:
                    p,e = action(f,perm)
                    tips = mask(bits(p,c['tips']))
                    opened = mask(bits(e,m))
                    placements.add((j,tips))
                    key = (j,tips,opened)
                    if key in states:
                        assert states[key]==uid
                        continue
                    states[key] = uid
                    # Split all sites that meet selected pentagons before
                    # collapsing those pentagons to fivefold tips.
                    caps = set(bits(f['nodes'],tips))
                    split = set(bits(sites,opened))
                    for v,pair in zip(sites,f['edges']):
                        if mask(pair)&tips:
                            assert v not in split
                            split.add(v)
                    faces = list(restore_tips(expand(t,split),caps))
                    code = map_code(faces,None)
                    assert fingerprint(code)==uid
                    model = reconstruct(g,perm,m)
                    assert labelled_stars(model)==labelled_stars(faces)
                    assert map_code(model,None)==code
                    core,n = contract(code)
                    assert fingerprint(core)==g['id'] and n==opened.bit_count()
                    for i,v in g['tips']:
                        assert perm[i] in caps
                        adjacent = {t.fid[t.twin[d]] for d in t.faces[perm[i]]}
                        neighbors = [(perm[q],w[k]) for q,ring,w in g['faces']
                                     for k,u in enumerate(ring) if u==v]
                        assert len(neighbors)==5 and all(k==3 for q,k in neighbors)
                        assert adjacent=={q for q,k in neighbors}
    assert count==len(set(states.values()))==sum(c[2] for c in expected.values())
    print('Verified',count,'unlabelled types,',len(placements),'labelled tip selections,',
          len(states),'labelled opening states',flush=True)


def build(args, *, family='paths', expected=EXPECTED, form_source=forms):
    """Export a family parametrized by completed forms, tips and ordinary openings."""
    data = form_source()
    index = [f for f,records in data]
    if args.forms_only:
        args.forms.parent.mkdir(parents=True,exist_ok=True)
        args.forms.write_text(compact(index))
        return
    make_index(data, expected)
    layouts = json.loads(args.layout.read_text())
    assert layouts.keys()=={f['id'] for f in index}
    for f in index:
        layout = layouts[f['id']]
        assert layout['outer'] not in f['nodes']
        xy = layout['xy']
        assert np.asarray(xy).shape==(1+max(v for ring,w in f['faces'] for v in ring),2)
        f.update(outer=layout['outer'],xy=xy)
    args.dest.mkdir(parents=True,exist_ok=True)
    (args.dest/f'{family}-data.js').write_text(f'const {family.capitalize()}Data = '+compact(index)+';\n')
    if not args.index_only:
        make_packs(data,args.source,args.dest,family=family,expected=expected)
    if args.check:
        verify(args.dest,family=family,expected=expected)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--dest',type=Path,default=Path('tmp/paths-dist'))
    cli.add_argument('--forms',type=Path,default=Path('tmp/paths-forms.json'))
    cli.add_argument('--layout',type=Path,default=Path('tmp/paths-layout.json'))
    cli.add_argument('--source',type=Path,default=Path('tmp/paths-real.json'))
    cli.add_argument('--forms-only',action='store_true')
    cli.add_argument('--index-only',action='store_true')
    cli.add_argument('--check',action='store_true')
    build(cli.parse_args())
