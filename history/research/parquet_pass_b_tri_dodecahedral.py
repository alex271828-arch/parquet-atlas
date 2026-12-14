"""Catalogue the entire dodecahedral chapter and audit why every core fiber is a singleton.

Each 5-sector is on a constant pentagon. In an ordinary decorated dodecahedron
the collapsed pentagonal panels have rectangles along all five edges. A whole
cupola's pentagonal crown has a rectangular wall on every edge as well. A
cut crown is a decagon. Hence every vertex with a 5-sector includes a 4. The
two vertex stars required for a contraction or for an opening are absent.
For the three modified-center states we additionally reconstruct and read all
768 maps. We read the 48 remaining exceptional maps from their terminal faces.
"""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import json

import networkx as nx

from parquet_rim10_family_orbits import _face_actions, _subset_orbits
from parquet_rim10_known_maps import (DECAGON, PENTAGON, RECTANGLE, TRIANGLE, cupola,
                                   edge, known_family, neighbors, rebuilt_core, sides)
from parquet_rim10_search_topology import map_code
from parquet_sixty_43443_controls import physical_b_layers
from parquet_sixty_ncap_witnesses import platonic
from parquet_sixty_trivalent_sweep import DATA,atomic_json,fingerprint

T22=((10,10),(10,4),(4,10),(10,4),(4,10))
Q25=((4,5,4),(4,10),(10,4),(4,10),(10,4))
DEGREES_T=(3,3,3,3,3)
DEGREES_Q=(4,3,3,3,3)
PHASE=('uncapped_diminution','whole_gyrated_cupola','cut_gyrated_cupola')


def mark_signature(faces):
    stars=defaultdict(set)
    for vertices,angles in faces:
        for v,a in zip(vertices,angles,strict=True):
            stars[v].add(a)
    assert all(4 in star for star in stars.values() if 5 in star)
    marks=set()
    for m in physical_b_layers(faces):
        assert (m.belt,m.degrees) in ((T22,DEGREES_T),(Q25,DEGREES_Q))
        marks.add('T22' if m.degrees==DEGREES_T else 'Q25')
    return marks


def replace_center(faces,center):
    """Replace the center panel, its five wall rectangles and five old triangles."""
    top=set(faces[center][0])
    assert faces[center][1]==PENTAGON
    disk={i for i,(r,w) in enumerate(faces) if top.intersection(r)}
    assert Counter(faces[i][1] for i in disk)==Counter({PENTAGON:1,RECTANGLE:5,TRIANGLE:5})
    adj=neighbors(faces)
    circuit=defaultdict(set);across={}
    for i in disk:
        for (a,b),other in zip(sides(faces[i][0]),adj[i],strict=True):
            if other in disk:continue
            assert edge(a,b) not in across
            across[edge(a,b)]=faces[other][1]
            circuit[a].add(b);circuit[b].add(a)
    assert len(circuit)==10 and all(len(v)==2 for v in circuit.values())
    base=[min(circuit)]
    base.append(min(circuit[base[0]]))
    while len(base)<10:
        v,=circuit[base[-1]]-{base[-2]}
        assert v not in base
        base.append(v)
    assert base[0] in circuit[base[-1]]
    if across[edge(*base[:2])]!=PENTAGON:base=base[1:]+base[:1]
    base=tuple(base)
    assert [across[edge(a,b)] for a,b in sides(base)]==[PENTAGON,RECTANGLE]*5
    outside=[f for i,f in enumerate(faces) if i not in disk]
    new=1+max(v for r,_ in outside for v in r)
    return ([*outside,(base,DECAGON)],[*outside,*cupola(base,False,new)],[*outside,*cupola(base,True,new)])


def modified_centers():
    _,graph,rings=platonic(10)
    graph=nx.Graph(graph)
    face_edges=defaultdict(set)
    for i,r in enumerate(rings):
        for v,w in sides(r):face_edges[edge(v,w)].add(i)
    panel_edge={e:edge(*sorted(two)) for e,two in face_edges.items()}
    around={}
    for i,r in enumerate(rings):
        around[i]=[next(iter(face_edges[edge(v,w)]-{i})) for v,w in sides(r)]

    center=0
    forced={center,*around[center]}
    stabilizer=[(g,a) for g,a in _face_actions(graph,rings) if a[center]==center]
    assert len(stabilizer)==10 and len(forced)==6
    records={}
    for more,_,group in _subset_orbits(sorted(set(around)-forced),stabilizer):
        deep=forced|set(more)
        required={e for e,v in face_edges.items() if v&deep}
        free=sorted(set(face_edges)-required)
        perms=[[free.index(edge(g[v],g[w])) for v,w in free] for g,_ in group]
        for mask in range(1<<len(free)):
            chosen=[i for i in range(len(free)) if (mask>>i)&1]
            if mask!=min(sum(1<<p[j] for j in chosen) for p in perms):continue
            beveled=required|{free[i] for i in chosen}
            eligible=set()
            for v in graph:
                k=sum(edge(v,w) in beveled for w in graph[v])
                d=sum(v in rings[i] for i in deep)
                if (k,d)==(2,0):eligible.add('T22')
                if (k,d)==(3,1):eligible.add('Q25')
            if not eligible:continue
            original=rebuilt_core(around,deep,{panel_edge[e] for e in beveled})
            assert mark_signature(original)==eligible
            for phase,fs in zip(PHASE,replace_center(original,center),strict=True):
                signature=mark_signature(fs)
                assert signature==eligible
                assert known_family(fs)==phase
                uid=fingerprint(map_code(fs,None))
                assert uid not in records
                records[uid]=dict(phase=phase,marks=sorted(signature),deep=sorted(deep),
                                  selected=[list(e) for e in sorted(beveled)])
    assert len(records)==768
    return records


def main():
    sources={}
    def read(p):
        raw=(DATA/p).read_bytes()
        sources[str(p)]=sha256(raw).hexdigest()
        return json.loads(raw)
    rim=read('parquet-rim10-families.json')
    q25=Path('parquet-sixty-single-quad')
    q=read(q25/'belt25-family.json')
    tr=read('parquet-pass-b-union/trivalent-q25.json')
    ternary=read(q25/'q25-exceptional-census/counts.json')['types']
    exceptional_q25=set(read(q25/'q25-classification.json')['new_type_hashes'])

    t={(s['deep'],s['cupolas'],s['cut']):s['unmarked_types'] for s in rim['augmented_core_counts_by_family']}
    single={(s['collapsed'],s['cupolas'],s['cut_cupolas']):s for s in q['by_family']}
    ordinary={}
    for k in sorted(t.keys()|single.keys()):
        qt=single.get(k,{})
        a,b,ab=t.get(k,0),qt.get('belt25',0),qt.get('also_trivalent_n10',0)
        assert 0<=ab<=min(a,b)
        if a+b-ab:ordinary[','.join(map(str,k))]=dict(collapsed=k[0],cupolas=k[1],cut=k[2],
                                                       T22_only=a-ab,Q25_only=b-ab,both=ab,types=a+b-ab)
    modified=modified_centers()
    assert exceptional_q25.isdisjoint(modified)
    assert set(ternary)&modified.keys()==set(ternary)-exceptional_q25
    exc={}
    for uid in sorted(exceptional_q25):
        row=ternary[uid];file=next(iter(row['witnesses'].values()))
        raw=read(q25/'q25-exceptional-census'/file)
        fs=[(tuple(f['vertices']),tuple(f['angles'])) for f in raw['faces']]
        assert fingerprint(map_code(fs,None))==uid and mark_signature(fs)=={'Q25'}
        exc[uid]=row['family']
    by_c=Counter()
    for s in ordinary.values():by_c[s['cupolas']]+=s['types']
    single_marks=Counter(','.join(r['marks']) for r in modified.values())
    assert single_marks=={'Q25,T22':522,'T22':18,'Q25':228}
    assert sum(by_c.values())+len(modified)+len(exc)==tr['exclusive_T22_Q25_union']
    result=dict(scope='All pass-B decorated-dodecahedron types and every B marking on them.',
                base='Dodecahedral graph; nonadjacent cupola seats, each whole or cut; collapsed original panels disjoint from seats and their neighbors; one bevel bit on each remaining free original edge; quotient by the 120 graph symmetries.',
                ordinary_count=sum(by_c.values()),ordinary_by_cupola_count=by_c,ordinary_by_face_decorations=ordinary,
                ordinary_B_marking_rule='For an old vertex face with k incident selected edges and d incident collapsed panels, its size is 3+k-d. The whole B belt is T22 at (2,0), Q25 at (3,1). Cupola incidence allows at most one selected edge there; all other face roles have a different word.',
                core_rule='All 5-sectors are on constant pentagons. In the ordinary family the deep panels and whole crowns touch a rectangle along each side. All three single-center states were reconstructed from panel adjacency and bevels and physically checked, as were all 48 exceptions. Every vertex with sector 5 includes sector 4, excluding both (5,6,6) and (3,5,3,5). No contraction or opening is possible.',
                single_center_modes=len(modified),single_center_types_by_mark=single_marks,
                single_center_types_by_phase=Counter(r['phase'] for r in modified.values()),
                modified_center_records=dict(sorted(modified.items())),other_exceptional_types=exc,
                exceptional_counts=Counter(exc.values()),distinct_types=tr['exclusive_T22_Q25_union'],
                distinct_singleton_ordinary_cores=tr['exclusive_T22_Q25_union'],source_sha256=sources)
    atomic_json(DATA/'parquet-pass-b-union'/'dodecahedral-chapter.json',result)
    print(result['ordinary_count'],len(modified),len(exc),result['distinct_types'])


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable the proof assertions')
    main()
