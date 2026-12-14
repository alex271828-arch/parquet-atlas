"""Diminish pentagonal rotundas, cupolas and pyramids on abstract pass-B parents.

Record reversible recipes relative to canonical parent darts and accept only
simple spherical parents with residual faces and positive vertex defects.
The maps in intermediate positions need not have an all-closed realization.
"""
from collections import Counter
from functools import cache
from hashlib import sha256
import json

from parquet_f_cap_witnesses import oriented_faces
from parquet_pass_b_birotunda_cores import rotunda, OUTPUT
from parquet_pass_b_ridge_parents import inspect
from parquet_pass_b_vertex_parents import raw_map, simple_pass
from parquet_rim10_search_topology import map_code
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_trivalent_sweep import atomic_json, fingerprint


@cache
def patch(kind, k):
    rim = list(range(k if kind == 'pyramid' else 2*k))
    if kind == 'pyramid':
        faces = [((100, i, (i+1)%k), (3, 3, 3)) for i in range(k)]
    elif kind == 'rotunda':
        assert k == 5
        faces = rotunda(0, rim, {})
    elif kind == 'cupola':
        top = [100+i for i in range(k)]
        faces = [(top, [k]*k)]
        for i in range(k):
            a, b = rim[2*i:2*i+2]
            faces.append(((top[i], top[(i+1)%k], b, a), (4,)*4))
            faces.append(((top[i], rim[2*i-1], a), (3,)*3))
    else:
        raise ValueError(kind)
    return tuple((tuple(r),tuple(w)) for r,w in faces), tuple(rim)


@cache
def model(kind,k):
    faces, rim = patch(kind,k)
    raw, _ = raw_map(oriented_faces([*faces, (rim, [len(rim)]*len(rim))]))
    return CoreTopology(raw)


SHAPES = (('rotunda',5), *(('cupola',k) for k in (5,4,3)),
          *(('pyramid',k) for k in (5,4,3)))


def matches(t, kind, k):
    pattern = model(kind,k)
    cut = len(pattern.faces)-1
    seen = set()
    for face in t.faces:
        if len(face)!=len(pattern.faces[0]):
            continue
        for d0 in face:
            root = pattern.faces[0][0]
            if t.label[d0] != pattern.label[root]:
                continue
            # Each cap is reflection symmetric. Forward dart maps suffice for
            # occurrence detection; gluing on a parent tests all rim placements.
            trace = {root:d0}
            pending = [root]
            while pending:
                d = pending.pop()
                e = trace[d]
                if t.label[e]!=pattern.label[d]:
                    break
                steps = [(pattern.follow[d], t.follow[e])]
                n = pattern.twin[d]
                if pattern.fid[n]!=cut:
                    steps.append((n,t.twin[e]))
                for v,w in steps:
                    if v in trace:
                        if trace[v]!=w:
                            break
                    else:
                        trace[v]=w
                        pending.append(v)
                else:
                    continue
                break
            else:
                if len(set(trace.values()))!=len(trace):
                    continue
                contained=frozenset(t.fid[e] for e in trace.values())
                if contained in seen or len(contained)!=cut:continue
                seen.add(contained)
                # The boundary edges appear in the reverse orientation of the
                # model base and must lead to pairwise distinct exterior darts.
                ring=[t.vid[t.follow[trace[pattern.twin[d]]]] for d in pattern.faces[-1]]
                if len(set(ring))!=len(ring):continue
                if any(t.fid[t.twin[trace[pattern.twin[d]]]] in contained for d in pattern.faces[-1]):continue
                yield contained,ring


def polygons(t):
    return [(tuple(t.vid[d] for d in f),tuple(t.label[d] for d in f)) for f in t.faces]


def grow(code,recipe):
    t=CoreTopology(code);p=polygons(t)
    face=recipe['face'];kind=recipe['cap'];k=recipe['k']
    cells,rim=patch(kind,k);old=p.pop(face)[0]
    assert len(old)==len(rim)
    vmap={i:old[(recipe['offset']+recipe['direction']*j)%len(rim)] for j,i in enumerate(rim)}
    fresh=max(t.vid.values())+1
    p.extend((tuple(vmap.get(v,fresh+v) for v in vertices),word) for vertices,word in cells)
    return map_code(p,None)


def options(code):
    t=CoreTopology(code);p=polygons(t);output={}
    for kind,k in SHAPES:
        for inside,rim in matches(t,kind,k):
            new=[cell for j,cell in enumerate(p) if j not in inside]
            if len(new)<3:continue
            new.append((rim, [len(rim)]*len(rim)))
            try:
                parent=map_code(new,None);key=fingerprint(parent)
                if key in output:continue
                u=CoreTopology(parent)
                if any(len({u.fid[u.twin[d]] for d in f})!=len(f) for f in u.faces):continue
                if any(len({u.vid[u.twin[d]] for d in s})!=len(s) for s in u.stars):continue
            except (ValueError,KeyError,AssertionError):
                continue
            recipe=None
            for j,f in enumerate(u.faces):
                if len(f)!=len(rim) or any(u.label[d]!=len(rim) for d in f):continue
                for shift in range(len(f)):
                    candidate=dict(move='cap',cap=kind,k=k,face=j,offset=shift,direction=1)
                    if grow(parent,candidate)==code:
                        recipe=candidate;break
                if recipe:break
            assert recipe is not None,(kind,k,key)
            output[key]=(parent,recipe)
    return output


def compound(source_name, out_name, ridge):
    source=OUTPUT/source_name
    records=json.loads(source.read_bytes())['roots']
    codes={r['key']:tuple(map(tuple,r['darts'])) for r in records};inputs=set(codes)
    terminals={};links={}
    def reduce(uid):
        if uid in terminals:return terminals[uid]
        c=codes[uid]
        choices=options(c)
        if not choices and ridge:
            cap,r=simple_pass(c,(3,4,5))
            if r is not None:choices={fingerprint(cap):(cap,dict(move='clip',**r))}
            else:choices=inspect(c)
        if not choices:
            terminals[uid]=uid;return uid
        parent=min(choices,key=lambda p:(p not in inputs,len(choices[p][0]),p))
        code,recipe=choices[parent]
        assert (len(CoreTopology(code).faces), len(code)) < (len(CoreTopology(c).faces), len(c))
        codes[parent]=code;links[uid]=dict(parent=parent,**recipe)
        terminals[uid]=reduce(parent)
        return terminals[uid]
    weights=Counter();counts=Counter()
    for row in records:
        key=reduce(row['key'])
        weights[key]+=row['pp_types'];counts[key]+=row['cores']
    moves=Counter((v.get('cap',v['move'])+str(v.get('k',''))) for v in links.values())
    result=dict(source=source_name,input_sha256=sha256(source.read_bytes()).hexdigest(),input_maps=len(records),
                root_count=len(weights),cores=sum(counts.values()),pass_types=sum(weights.values()),reduction_counts=moves,
                roots=[dict(key=key,cores=counts[key],pp_types=weight,darts=codes[key]) for key,weight in weights.most_common()],
                old_to_root={r['key']:terminals[r['key']] for r in records},parent_of=links)
    atomic_json(OUTPUT/out_name,result)
    print(source_name,len(records),len(weights),moves,sum(weights.values()),flush=True)


if __name__=='__main__':
    import sys
    if 'vertex' in sys.argv:compound('vertex-parent-families.json','cap-vertex-parent-families.json',False)
    else:compound('ridge-parent-families.json','cap-ridge-parent-families.json',True)
