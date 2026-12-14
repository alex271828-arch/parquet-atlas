"""Certify curvature lower bounds for H82 disks with all Q words unresolved.

Run with python3.10. HiGHS selects vertex weights. Only the subsequent exact
integer evaluation of those weights decides whether a disk is rejected.
"""
from collections import Counter
import csv
from fractions import Fraction
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

OUT = Path(__file__).resolve().parents[1] / 'output'
Q = sorted({(90,) * 4} | {w[i:]+w[:i] for w in ((60, 120, 60, 120),
                                                  (60, 60, 120, 120))
                            for i in range(4)})


def curvature_bound(faces, base, restrictions=None):
    edges = Counter()
    pentagons = Counter()
    for f in faces:
        edges.update(tuple(sorted((a,b))) for a,b in zip(f, f[1:] + f[:1]))
        if len(f) == 5:
            pentagons.update(f)
    rim = {v for edge,n in edges.items() if n == 1 for v in edge}
    sealed = sorted(set().union(*faces) - rim)
    idx = {v:i for i,v in enumerate(sealed)}
    # Sealed vertices without a pentagon have a multiple of 30 degrees of
    # positive defect. Each pentagon corner otherwise costs at least 12.
    charges = [12*pentagons[v] if pentagons[v] else 30 for v in sealed]
    fixed_charge = sum(charges) + 12 * sum(pentagons[v] for v in rim)
    linear = [360 - k for k in charges]
    quadrangles = []
    for fi,f in enumerate(faces):
        if len(f) == 4:
            words = [w for w in Q if all(w[i] == 60 for i,v in enumerate(f) if v in base)]
            if restrictions is not None and fi in restrictions:
                words = [w for w in words if w in restrictions[fi]]
            assert words
            quadrangles.append([[(idx[v],a) for v,a in zip(f,w) if v in idx] for w in words])
        else:
            corner = {3:60,5:108}[len(f)]
            for v in f:
                if v in idx:
                    linear[idx[v]] -= corner

    # For weight t in [0,1], K_v >= t K_v + (1-t) charge_v.
    # Each Q independently takes whichever whole word maximizes the angle
    # contribution to weighted sealed vertices. This permits extra possibilities.
    n = len(sealed)
    rows = []
    for j,words in enumerate(quadrangles):
        for word in words:
            row = np.zeros(n+len(quadrangles))
            row[n+j] = -1
            for i,a in word:
                row[i] = a
            rows.append(row)
    if rows:
        sol = linprog([-a for a in linear]+[1]*len(quadrangles), A_ub=rows,
                      b_ub=[0]*len(rows), bounds=[(0,1)]*n+[(0,None)]*len(quadrangles),
                      method='highs')
        assert sol.success
        weights = [min(1,max(0,Fraction(float(t)).limit_denominator(10000)))
                   for t in sol.x[:n]]
    else:
        weights = [int(a > 0) for a in linear]
    return (fixed_charge + sum(t*a for t,a in zip(weights,linear))
            - sum(max(sum(weights[i]*a for i,a in word) for word in words)
                  for words in quadrangles))


def first_layer_domains(record, masks):
    # The collar builder traverses each edge panel backward along the root
    # edge and starts each wedge at the root corner. Check those orientations
    # against the actual cycles, including the contacts after a forced zip.
    words = ((60,)*3,(60,120,60,120),(60,60,120,120),(60,120,120,60))
    angle = {3:60,4:90,5:108,6:120}
    faces,labels = zip(*record['faces'])
    root = faces[0]
    assert len(root)==5 and set(labels[0])=={5}
    restrictions = {}
    for i in range(5):
        panel,prev = faces[1+i],faces[1+(i-1)%5]
        a,b = faces[6+2*i:8+2*i]
        assert panel[:2]==[root[(i+1)%5],root[i]]
        assert a[0]==b[0]==root[i] and a[1]==prev[-1]
        assert a[-1]==b[1] and b[-1]==panel[2]
        for k,fi in enumerate((1+i,6+2*i,7+2*i)):
            original = tuple(angle[c] for c in labels[fi])
            assert original in (words[::2] if k==0 else words)
            domain = [w for j,w in enumerate(words) if int(masks[3*i+k],16) & (1<<j)]
            assert domain and all(len(w)==len(faces[fi]) for w in domain)
            if k==0:
                assert domain==[words[0 if len(panel)==3 else 2]]
            restrictions[fi] = domain
    return restrictions


def main():
    with (OUT/'parquet-c5-h82-second-layer.csv').open() as f:
        wanted = {r['cyclic_triples'] for r in csv.DictReader(f) if r['common_face_words_on_rim']=='1'}
    with (OUT/'parquet-c5-h82-next-z-words.csv').open() as f:
        masks = {r['cyclic_triples']:r['domains'] for r in csv.DictReader(f)}
    bounds = []
    restricted = []
    with gzip.open(OUT/'parquet-c5-h82-outer-collars.jsonl.gz','rt') as f:
        for rec in map(json.loads,f):
            if rec['shape'] in wanted:
                wanted.remove(rec['shape'])
                faces = [v for v,_ in rec['faces']]
                bounds.append(curvature_bound(faces,set(faces[0])))
                domains = first_layer_domains(rec,masks[rec['shape']])
                restricted.append(curvature_bound(faces,set(faces[0]),domains))
    assert len(bounds)==348 and not wanted
    print(f'{sum(b>720 for b in bounds)}/348 above 720; range {min(bounds)}..{max(bounds)}')
    assert all(b<=r for b,r in zip(bounds,restricted))
    print(f'after first-layer propagation: {sum(r>720 for r in restricted)}/348 above 720;'
          f' range {min(restricted)}..{max(restricted)}')
    with gzip.open(OUT/'parquet-pass-5-maps.jsonl.gz','rt') as f:
        for row in map(json.loads,f):
            marks = [i for i,w in row['pentagon_marks'] if w=='H82']
            if marks and len(row['faces'])==92:
                break
        else:
            raise ValueError('snub control missing')
    fs = [v for v,_ in row['faces']]
    root = set(fs[marks[0]])
    inside = {marks[0]}
    for _ in range(2):
        vertices = {v for j in inside for v in fs[j]}
        inside = {i for i,f in enumerate(fs) if vertices.intersection(f)}
    assert len(inside)==31
    actual = curvature_bound([fs[i] for i in inside],root)
    assert actual <= 720 and curvature_bound(fs,root)==720
    assert masks['TTT TTT TTT TTT TTT']=='1'*15
    assert all(len(f)==3 for i,f in enumerate(fs) if i!=marks[0] and root.intersection(f))
    print(f'snub two-layer lower bound {actual}; whole snub 720')


if __name__=='__main__':
    main()
