"""Convert ordinary-core representatives to the signed joins of the Parquet Atlas.

Run from CRP after parquet_diamond_realizations.py. The local index follows
parquet_two_diamonds.catalogue() exactly, including the choice of labelled
representative within each orbit. Per-core geometric coordinates use the
model's native point order after applying the corresponding automorphism.
"""
import argparse
import csv
import gzip
import json
from collections import defaultdict, Counter
from pathlib import Path

import numpy as np
from parquet_diamond_realizations import load_cores
from parquet_pass_b_saturated_parents import CoreTopology, raw_map, dart_alignment, fingerprint
from parquet_rim10_search_topology import map_code
from parquet_sixty_q27_two_core_audit import expand
from parquet_two_diamonds import (templates, template_faces, catalogue, available,
    rule, NAMES, EDGES, G, move, relabel, face_map)
from parquet_wheel_explorer_index import contacts, identify, permutations, geometry
from parquet_wheel_catalogue import entry


def mask(items, alphabet):
    return sum(1 << alphabet.index(i) for i in items)


def template(w):
    """Align the two labelled disks with the canonical map."""
    fs = [tuple(zip(*f)) for f in template_faces(w)]
    raw, names = raw_map(fs)
    code = map_code(fs, None)
    order, _ = dart_alignment(raw, code)
    t = CoreTopology(code)
    disk = CoreTopology(raw)
    numbering = [t.fid[order[f[0]]] for f in disk.faces]
    face_order = [numbering.index(i) for i in range(len(numbering))]
    nodes = [numbering[i] for i in (4,5,6,7,18,19,20,21)]
    vname = {t.vid[order[d]]:name for d,name in enumerate(names)}
    vi = {v:i for i,v in enumerate(sorted(vname))}
    faces = [[[vi[t.vid[d]] for d in f],[t.label[d] for d in f]] for f in t.faces]
    site = {tuple(sorted(e)):vi[v] for e,v in zip(contacts(t), t.optional)}
    edges = [[NAMES.index(x) for x in e] for e in EDGES]
    points = [site[tuple(sorted(nodes[i] for i in edge))] for edge in edges]
    group = {''.join(NAMES[nodes.index(p[f])] for f in nodes):p for p in permutations(t)}
    order = [g for g in G if move(w,g)==w]
    assert set(order)==set(group)
    idx = dict(word=w, id=fingerprint(code), labels=NAMES, nodes=nodes, edges=edges,
               points=points, faces=faces, faceOrder=face_order, group=[group[g] for g in order],
               vertexNames=[vname[v] for v in sorted(vi)], cores=[])
    return code, idx, group


def point_action(k, position, g):
    """Lift a template automorphism fixing the tips to the split vertices."""
    by_star = {frozenset(k.fid[d] for d in s):s[0] for s in k.stars}
    assert len(by_star) == len(k.stars)
    f = [position.index(g[x]) for x in position]
    a = {v:by_star[frozenset(f[i] for i in incident)] for incident,v in by_star.items()}
    perm = [k.points.index((a[v],f[i] if i>=0 else -1)) for v,i in k.points]
    assert sorted(perm) == list(range(len(k.points)))
    return np.argsort(perm)


def pack_core(idx, group, code, core, cat, choices):
    """Map every anonymous mask to its canonical labelled opening pattern."""
    k = CoreTopology(core)
    fid, tips = identify(k,core,code)
    caps = fid[len(k.faces):]
    def name(f):
        return NAMES[idx['nodes'].index(f)]
    def labels(g):
        return frozenset(name(g[p]) for p in caps)
    placement = min(group.values(),key=lambda g: sorted(labels(g)))
    selected = labels(placement)
    position = [placement[i] for i in fid[:len(k.faces)]]
    sites = [''.join(sorted([name(position[i]),name(position[j])])) for i,j in contacts(k)]
    assert set(sites)==set(available(selected)) and cat['sites']==list(k.optional)
    stab = [g for g in group if relabel(selected,g)==selected]
    actions = {g:point_action(k,position,group[g]) for g in stab}
    members = {}
    for i,m in enumerate(cat['masks']):
        opened = frozenset(e for j,e in enumerate(sites) if m>>j&1)
        g = min(stab,key=lambda p:sorted(relabel(opened,p)))
        o = relabel(opened,g)
        assert o not in members
        members[o] = (i,actions[g])
    w = idx['word']
    patterns = choices[w,selected]
    assert set(patterns)==members.keys()
    order, maps = zip(*(members[o] for o in patterns))
    c = dict(k=k, cid=fingerprint(core), faces=fid, tips=tips, caps=caps,
             base=placement, sites=[EDGES.index(e) for e in sites], order=list(order),
             point_maps=maps, selected=selected, patterns=patterns)
    test = rule(w, selected)
    positive, pairs = [], []
    if test is not None:
        l,r = test
        if r is None:
            positive.append(mask(l,EDGES))
        else:
            pairs.append([mask(l,EDGES),mask(r,EDGES)])
    record = dict(tips=mask(selected,NAMES), masks=[mask(o,EDGES) for o in patterns],
                  positive=positive,pairs=pairs)
    return c,record


def make_index(dest):
    choices = defaultdict(list)
    with open('output/parquet-two-diamonds.csv') as stream:
        rows = list(csv.DictReader(stream))
    for n,(w,s,o) in enumerate(catalogue(),1):
        assert rows[n-1] == dict(index=str(n),template=w,tips=''.join(sorted(s)),openings=' '.join(sorted(o)))
        choices[w,s].append(o)
    assert len(rows)==n==13384
    table = {}
    roots = [template(w) for w in templates()]
    lookup = {idx['id']:(code,idx,group) for code,idx,group in roots}
    data = {}
    for row,core in load_cores():
        code,idx,group = lookup[row['template']]
        uid=row['core']
        table[uid] = entry(core)
        c,r = pack_core(idx, group, code, core, table[uid], choices)
        key = idx['word'], c['selected']
        assert key not in data and len(r['masks'])==int(row['types'])
        data[key] = (c,r)
    assert data.keys()==choices.keys() and len(data)==156
    payload = [idx for _,idx,_ in roots]
    for idx in payload:
        idx['cores']=[data[w,s][1] for w,s in choices if w==idx['word']]
    dest.mkdir(parents=True,exist_ok=True)
    (dest/'diamond-data.js').write_text('const DiamondData = '+json.dumps(payload,separators=(',',':'))+';\n')
    print('Index',[(t['word'],len(t['cores']),sum(len(c['masks']) for c in t['cores'])) for t in payload],flush=True)
    return data,table,choices,payload


def labelled_stars(faces):
    """A vertex is identified by its incident facets and the angles there."""
    stars=defaultdict(list)
    for i,(cycle,angles) in enumerate(faces):
        for v,k in zip(cycle,angles):
            stars[v].append((i,k))
    return sorted(tuple(s) for s in stars.values())


def reconstruct(g, face_order, mask):
    """Recover the exact face order of the signed-word construction from a mesh."""
    closed = {b:a for site,a,b in g['sites'] if not mask>>site&1}
    result = {}
    for f,ring,labels in g['faces']:
        vs,ks=[],[]
        mapped=[closed.get(v,v) for v in ring]
        for i,v in enumerate(mapped):
            if v!=mapped[i-1]:
                vs.append(v)
                ks.append(3 if v==mapped[(i+1)%len(mapped)] else labels[i])
        result[face_order[f]]=vs,ks
    return [result[f] for f in sorted(result)]


def build(dest, source, check):
    data,table,choices,payload = make_index(dest)
    if not source:
        return
    metrics = json.loads(source.read_text())
    saved=Path('tmp/dia-open/x.json.gz')
    audit=json.load(gzip.open(saved,'rt')) if saved.exists() else {}
    out=dest/'diamonds'
    out.mkdir(exist_ok=True)
    seen=set()
    sectors=Counter()
    for j,w in enumerate(templates(),1):
        pack=[]
        for key in choices:
            if key[0]!=w:
                continue
            c,r=data[key]
            uid=c['cid']
            original=metrics[uid]
            assert original['masks']==table[uid]['masks']
            order=c['order']
            xyz=np.asarray(original['xyz']).reshape(len(order),-1,3)
            if uid not in audit:
                audit[uid]=[]
                for m in original['masks']:
                    fs=expand(c['k'],{v for i,v in enumerate(c['k'].optional) if m>>i&1})
                    sector='B' if any(sorted(b)==[3,6,6,6,6] for a,b in fs) else 'Z'
                    audit[uid].append([m,fingerprint(map_code(fs,None)),sector])
            for i,p in zip(order,c['point_maps']):
                xyz[i]=xyz[i,p]
            rec=dict(original,xyz=xyz)
            g=geometry(c,None,rec,audit[uid])
            assert np.isfinite(np.asarray(g['basis'])).all()
            for index,(m,(uid2,sector)) in enumerate(zip(r['masks'],g['info'])):
                assert uid2 not in seen
                seen.add(uid2)
                sectors[sector]+=1
                for site,a,b in g['sites']:
                    distance=np.linalg.norm(xyz[order[index],a]-xyz[order[index],b])
                    assert distance>1e-6 if m>>site&1 else distance<1e-7
                if check:
                    fs=face_map(w,c['selected'],c['patterns'][index])
                    assert fingerprint(map_code(fs,None))==uid2
                    model=reconstruct(g,payload[j-1]['faceOrder'],m)
                    assert labelled_stars(fs)==labelled_stars(model)
            pack.append(g)
        (out/f'{j}.json').write_text(json.dumps(pack,separators=(',',':'),allow_nan=False))
        print(j,w,len(pack),len(seen),flush=True)
    assert len(seen)==13384 and sectors=={'B':13253,'Z':131}
    print('Distinct maps',len(seen),sectors)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--dest',type=Path,default=Path('tmp/ddist'))
    cli.add_argument('--source',type=Path,default=Path('tmp/dreal.json'))
    cli.add_argument('--index-only',action='store_true')
    cli.add_argument('--check',action='store_true',help='Compare the IDs against the signed-word generator.')
    args=cli.parse_args()
    build(args.dest,None if args.index_only else args.source,args.check)
