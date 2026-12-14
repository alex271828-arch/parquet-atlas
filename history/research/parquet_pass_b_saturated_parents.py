"""Normalize all equal-angle tips and prescribe an inverse for every original core."""
from collections import Counter, defaultdict
from functools import cache
from hashlib import sha256
import gzip
import json

from parquet_f_cap_witnesses import oriented_faces
from parquet_pass_b_vertex_parents import OUT, CoreTopology, clipped_faces, remove_caps, raw_map
from parquet_rim10_search_topology import map_code
from parquet_sixty_q27_contract_maps import canonical
from parquet_sixty_q27_core_geometry_control import dart_alignment
from parquet_sixty_trivalent_sweep import atomic_json, fingerprint


def cap_tips(code):
    t=CoreTopology(code)
    tips=[s[0] for s in t.stars if len(s) in (3,4,5) and all(t.label[d]==3 for d in s)]
    if not tips:
        return code, []
    faces=oriented_faces([(tuple(v),tuple(w)) for v,w in clipped_faces(code, dict(tips=tips,contacts=[]))])
    raw,_=raw_map(faces)
    c=canonical(*zip(*raw))
    m,_=dart_alignment(raw,c)
    topo=CoreTopology(c)
    at_first_cap=sum(len(v) for v,w in faces[:len(t.faces)])
    cap_faces=sorted({topo.fid[m[d]] for d in range(at_first_cap,len(raw))})
    assert len(cap_faces)==len(tips)
    return c, cap_faces


def saturate(code):
    t=CoreTopology(code)
    want=set()
    for s in t.stars:
        if len(s)==3 and sum(t.label[d]==6 for d in s)==2:
            d,=(d for d in s if t.label[d]==t.label[t.follow[t.twin[d]]]==6)
            want.add(d)
    drop={d for d in want if t.twin[d] in want}
    if not drop:
        return code, []
    remaining=[d for d in range(len(code)) if d not in drop]
    pos={d:i for i,d in enumerate(remaining)}
    contracted={t.follow[d] for d in drop}
    raw=[(3 if d in contracted else t.label[d],
          pos[t.follow[t.follow[d]] if t.follow[d] in drop else t.follow[d]],
          pos[t.twin[d]]) for d in remaining]
    c=canonical(*zip(*raw))
    align,_=dart_alignment(raw,c)
    marked=sorted(sorted((align[pos[t.follow[d]]],align[pos[t.follow[q]]]))
                  for d in drop for q in [t.twin[d]] if d<q)
    return c,marked


def unsaturate(code,marked):
    if not marked:
        return code
    t=CoreTopology(code)
    sites={t.vid[p]:(p,q) for p,q in marked}
    assert len(sites)==len(marked)
    ends={}
    for s in t.stars:
        if s[0] not in sites:
            for d in s: ends[d]=[s[0]]
            continue
        split=sites[s[0]]
        assert len(s)==4 and all(d in s and t.label[d]==3 for d in split)
        for j,d in enumerate(s):
            if d not in split:
                ends[d]=[d]
            else:
                assert s[j-1] not in split and s[(j+1)%4] not in split
                ends[d]=[s[j-1],s[(j+1)%4]]
    polygons=[]
    for f in t.faces:
        ring=[];word=[]
        for d in f:
            ring.extend(ends[d])
            word.extend([6,6] if len(ends[d])==2 else [t.label[d]])
        polygons.append((ring,word))
    return map_code(polygons,None)


@cache
def normalize(code):
    augmented,cap_faces=cap_tips(code)
    target,opened=saturate(augmented)
    before=unsaturate(target,opened)
    assert before==augmented
    if cap_faces:
        before,_=remove_caps(CoreTopology(before),cap_faces)
    assert before==code
    return target,dict(open_pairs=opened,remove_cap_faces=cap_faces)


def run():
    source=OUT/'residual-core-codes.json.gz'
    codes=json.load(gzip.open(source,'rt'))
    w=json.loads((OUT/'ordinary-core-union.json').read_bytes())['fibers']
    first=set()
    root_ids={}
    root_codes={}
    recipes={}
    depth=Counter()
    for uid,raw in codes.items():
        c=tuple(map(tuple,raw));key=uid;steps=0
        while True:
            output,inverse=normalize(c)
            out=fingerprint(output)
            if not steps:first.add(out)
            if output==c:break
            assert steps<2
            edge=dict(parent=out,**inverse)
            assert recipes.setdefault(key,edge)==edge
            c=output;key=out;steps+=1
        root_ids[uid]=key;root_codes[key]=c;depth[steps]+=1
    sizes=Counter(root_ids.values())
    weights=Counter()
    for uid,key in root_ids.items():weights[key]+=w[uid]['types']
    return dict(source_sha256=sha256(source.read_bytes()).hexdigest(),
                first_step_parents=len(first),roots=len(root_codes),depths=dict(sorted(depth.items())),
                root_codes=root_codes,core_roots=root_ids,parent_of=recipes,
                core_counts=dict(sizes),type_counts=dict(weights))


if __name__=='__main__':
    r=run()
    atomic_json(OUT/'saturated-core-families.json',r)
    print(r['first_step_parents'],r['roots'],r['depths'])
