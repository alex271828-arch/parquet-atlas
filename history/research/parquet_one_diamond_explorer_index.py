"""Build the One diamond and its extensions index and verified model packs.

Run from CRP with Python 3.10 after parquet_one_diamond_realizations.py.
The atlas uses the printed form labels and the CSV's choice of representatives.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path

import numpy as np
import parquet_one_diamond as d
from parquet_diamond_explorer_index import mask, point_action, reconstruct, labelled_stars
from parquet_pass_b_q9_marks import read_marks
from parquet_pass_b_saturated_parents import CoreTopology, raw_map, dart_alignment
from parquet_rim10_search_topology import map_code
from parquet_sixty_q27_contract_maps import contract
from parquet_sixty_q27_two_core_audit import expand
from parquet_sixty_trivalent_sweep import fingerprint
from parquet_wheel_explorer_index import contacts, permutations, geometry


def index_form(f):
    """Keep face numbers and contact labels exactly as in the printed register."""
    faces = d.DISK + f['complement']
    raw, vertices = raw_map(faces)
    t = CoreTopology(raw)
    assert fingerprint(map_code(faces, None)) == f['form_id']
    nodes = f['faces']
    labels = f['letters']
    edges = [[labels.index(x) for x in e] for e in d.EDGES[f['shape']].split()]
    sites = {pair: vertices[v] for pair, v in zip(contacts(t), t.optional)}
    points = [sites[tuple(sorted((nodes[i], nodes[j])))] for i,j in edges]
    label_group = {''.join(labels[nodes.index(g[i])] for i in nodes): g
                   for g in permutations(t)}
    assert sorted(label_group) == f['symmetries']
    group = [label_group[spelling] for spelling in f['symmetries']]
    assert group[0] == list(range(len(faces)))
    extra = {k: f[k] for k in ('shape', 'template', 'template_id', 'eligible',
                               'maximal', 'full_only', 'outer', 'xy')}
    return dict(id=f['form_id'], nodes=nodes, labels=labels, edges=edges,
                points=points, faces=faces, group=group, cores=[], **extra)


def index_core(f, s, patterns):
    edges = d.EDGES[f['shape']].split()
    test = f['conditions'].get(''.join(s))
    alternating, pairs, positive = None, [], []
    if test:
        alternating = [mask(side, edges) for side in test[1:]]
        if test[0] == 'hit':
            positive.append(alternating[0])
        else:
            assert test[0] == 'sync'
            pairs.append(alternating)
    masks = [mask(o, edges) for o in patterns]
    return dict(tips=mask(s, f['letters']), masks=masks, positive=positive,
                pairs=pairs, alternating=alternating)


def make_index(dest):
    forms = d.forms()
    index = [index_form(f) for f in forms]
    choices = defaultdict(list)
    with open('output/parquet-one-diamond.csv') as src:
        rows = list(csv.reader(src))[1:]
    for n, (i, f, s, o) in enumerate(d.catalogue(forms), 1):
        assert rows[n-1] == list(map(str, [n, f['shape'], f['template'], f['form'],
                                            i, ''.join(s), ' '.join(o)]))
        choices[f['form'], s].append(o)
        assert i == len(choices)
    assert len(rows) == n == 4185 and len(choices) == 446 and len(forms) == 83
    for (j, s), patterns in choices.items():
        index[j-1]['cores'].append(index_core(forms[j-1], s, patterns))
    dest.mkdir(parents=True, exist_ok=True)
    body = json.dumps(index, separators=(',', ':'), allow_nan=False)
    (dest/'one-data.js').write_text('const OneData = ' + body + ';\n')
    print('Indexed 83 forms, 446 cores, 4,185 CSV rows', flush=True)
    return forms, index, choices


def align_core(f, t, s):
    """Match all ordinary-core faces, restored tips and contact labels."""
    faces = d.face_map(f, s, ())
    core = map_code(faces, None)
    k = CoreTopology(core)
    uid = fingerprint(core)
    raw, _ = raw_map(faces)
    a = CoreTopology(raw)
    align, _ = dart_alignment(raw, core)
    names = dict(zip(t['nodes'], t['labels']))
    surviving = [i for i in range(len(t['faces'])) if names.get(i) not in s]
    assert len(surviving) == len(k.faces)
    position = [None]*len(k.faces)
    for i, face in enumerate(a.faces):
        position[k.fid[align[face[0]]]] = surviving[i]
    assert sorted(position) == surviving
    caps = sorted(set(names)-set(surviving))
    cell, _ = raw_map(t['faces'])
    disk = CoreTopology(cell)
    tips = []
    for p in caps:
        around = {disk.fid[disk.twin[q]] for q in disk.faces[p]}
        star, = [z for z in k.stars if {position[k.fid[x]] for x in z} == around]
        assert len(star) == 5 and all(k.label[x] == 3 for x in star)
        tips.append(star[0])
    assert sorted(tips) == [z[0] for z in k.stars if len(z)==5 and all(k.label[x]==3 for x in z)]
    sites = [''.join(sorted(names[position[x]] for x in pair)) for pair in contacts(k)]
    assert sorted(sites) == d.available(f, s)
    return dict(cid=uid, k=k, faces=position, base=t['group'][0], caps=caps, tips=tips,
                sites=[d.EDGES[t['shape']].split().index(e) for e in sites]), sites


def model_pack(f, t, s, patterns, metrics, later):
    c, sites = align_core(f, t, s)
    k = c['k']
    rec = metrics[c['cid']]
    xyz = np.asarray(rec['xyz']).reshape(len(patterns), -1, 3)
    assert xyz.shape == (len(patterns), len(k.points), 3)
    group = d.group(f)
    stab = [i for i,g in enumerate(group) if d.image(s,g)==s]
    actions = {i:point_action(k,c['faces'],t['group'][i]) for i in stab}
    idx = {}
    ids = []
    for j, m in enumerate(rec['masks']):
        opened = [e for bit,e in enumerate(sites) if m>>bit & 1]
        i = min(stab, key=lambda x:d.image(opened,group[x]))
        pattern = d.image(opened,group[i])
        assert pattern not in idx
        idx[pattern] = j
        xyz[j] = xyz[j,actions[i]]
        actual = expand(k, {v for bit,v in enumerate(k.optional) if m>>bit & 1})
        uid = fingerprint(map_code(actual,None))
        sector = 'B'
        if uid in later:
            row = later[uid]
            assert row['core']==c['cid'] and row['opened_sites']==len(pattern)
            sector = row['sector']
        ids.append([m, uid, sector])
    assert set(patterns)==set(idx)
    c['order'] = [idx[o] for o in patterns]
    pack = geometry(c, t, dict(rec, xyz=xyz), ids)
    assert np.isfinite(np.asarray(pack['basis'])).all()
    return pack


def build(dest, source, check):
    forms, index, choices = make_index(dest)
    if source is None:
        return
    metrics = json.loads(source.read_text())
    with gzip.open('output/parquet-construction-roots.json.gz','rt') as stream:
        later = {k:v for k,v in json.load(stream)['types'].items() if v['core'] in metrics}
    out = dest/'one'
    out.mkdir(exist_ok=True)
    seen = set()
    sectors = Counter()
    for f,t in zip(forms,index):
        models = []
        for i,s in enumerate(d.tips(f)):
            p = choices[f['form'],s]
            g = model_pack(f,t,s,p,metrics,later)
            models.append(g)
            assert len(g['info'])==len(p)
            for uid, sector in g['info']:
                assert uid not in seen
                seen.add(uid)
                sectors[sector]+=1
        (out/f"{f['form']}.json").write_text(json.dumps(models, separators=(',',':'), allow_nan=False))
        if f['form']%10 == 0:
            print('Finished form',f['form'],'types',len(seen),flush=True)
    assert len(seen)==4185 and sectors=={'B':4028, 'Z':117, 'C4':3, 'C10':12, 'C6':24, 'C5':1}
    assert set(later)<=seen and sum(sectors.values())-sectors['B']==len(later)
    print('Distinct maps',len(seen),sectors,flush=True)
    if check:
        verify(out,forms,index,choices)


def verify(out, forms, index, choices):
    """Check every model and distinct labelled placement from the written files."""
    triples = {}
    count = 0
    for f,t in zip(forms,index):
        models = json.loads((out/f"{f['form']}.json").read_text())
        edges = d.EDGES[t['shape']].split()
        letters = dict(zip(t['nodes'],t['labels']))
        disk = CoreTopology(raw_map(t['faces'])[0])
        actions = list(zip(d.group(f),t['group']))
        assert len(models)==len(t['cores'])
        for s,c,g in zip(d.tips(f), t['cores'], models):
            patterns = choices[f['form'],s]
            assert len(patterns)==len(c['masks'])==len(g['info'])
            assert sorted(letters[i] for i,v in g['tips'])==list(s)
            coords = np.asarray(g['basis'])
            if g['weights']:
                coords = np.asarray(g['weights']) @ coords
            coords = coords.reshape(len(patterns),-1,3)
            for o,m,(uid,sector),xyz in zip(patterns,c['masks'],g['info'],coords):
                assert mask(o,edges)==m
                assert np.isfinite(xyz).all()
                count += 1
                for site,a,b in g['sites']:
                    dist = np.linalg.norm(xyz[a]-xyz[b])
                    assert dist>1e-6 if m>>site&1 else dist<1e-7
                for letter_perm,face_perm in actions:
                    sel,opened = d.image(s,letter_perm),d.image(o,letter_perm)
                    key = f['form'],sel,opened
                    if key in triples:
                        assert triples[key]==uid
                        continue
                    triples[key]=uid
                    full = d.face_map(f,sel,opened)
                    model = reconstruct(g,face_perm,m)
                    assert labelled_stars(full)==labelled_stars(model)
                    code = map_code(model,None)
                    assert fingerprint(code)==uid
                    assert bool(read_marks(code)[2])==(sector=='B')
                    core,n = contract(code)
                    assert fingerprint(core)==g['id'] and n==len(opened)
                    for i,v in g['tips']:
                        assert letters[face_perm[i]] in sel
                        neighbors = [(face_perm[j],w[q]) for j,ring,w in g['faces']
                                     for q,u in enumerate(ring) if u==v]
                        assert len(neighbors)==5 and all(k==3 for j,k in neighbors)
                        expected = {disk.fid[disk.twin[p]] for p in disk.faces[face_perm[i]]}
                        assert expected=={j for j,k in neighbors}
        print('Checked form',f['form'],'of 83',end='\r',flush=True)
    assert count==len(set(triples.values()))==4185 and len(triples)==5446
    print('All',count,'types and',len(triples),'labelled states verified.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--dest',type=Path,default=Path('tmp/one-dist'))
    cli.add_argument('--source',type=Path,default=Path('tmp/one-real.json'))
    cli.add_argument('--index-only',action='store_true')
    cli.add_argument('--check',action='store_true')
    args=cli.parse_args()
    build(args.dest,None if args.index_only else args.source,args.check)
