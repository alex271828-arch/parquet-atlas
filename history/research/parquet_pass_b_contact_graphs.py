"""Group Q27 cores by the graph of pentagon contacts and its seed triangles.

Graph isomorphism uses two independent canonical labellers. The graph alone
indexes families; the original unmarked core and its allowed openings determine
the types. Every reported family size counts just the expansions carrying Q27.
"""
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path

import igraph
import pynauty

from parquet_sixty_43334_folded_q27 import ARCHIVE,core_codes
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_trivalent_sweep import DATA,atomic_json

OUT=DATA/'parquet-pass-b-union'


def canonical(colors,edges):
    graph=igraph.Graph(n=len(colors),edges=edges)
    perm=graph.canonical_permutation(color=colors)
    canonical_graph=graph.permute_vertices(perm)
    canonical_colors=[None]*len(colors)
    for i,c in enumerate(colors):canonical_colors[perm[i]]=c
    key=(tuple(canonical_colors),tuple(sorted(tuple(sorted(v)) for v in canonical_graph.get_edgelist())))
    partition=[{i for i,c in enumerate(colors) if c==k} for k in sorted(set(colors))]
    other=pynauty.Graph(len(colors),vertex_coloring=partition,adjacency_dict={i:graph.neighbors(i) for i in range(len(colors))})
    return key,(tuple(map(len,partition)),pynauty.certificate(other))


def count():
    sources=['q27-marks.json']
    checks={f:sha256((OUT/f).read_bytes()).hexdigest() for f in sources}
    rows=json.loads((OUT/sources[0]).read_bytes())['cores']
    classification=json.loads((ARCHIVE/'classification.json').read_bytes())
    codes=core_codes(classification)
    forward={};back={};groups={};refined=defaultdict(set)
    controls=json.loads((ARCHIVE/'positive-control/opening-family-counts.json').read_bytes())['families']
    reference={r['core']:r for r in controls}
    def label(colors,edges):
        g,h=canonical(colors,edges)
        assert forward.setdefault(g,h)==h and back.setdefault(h,g)==g
        return g
    hist=Counter()
    for uid,row in sorted(rows.items()):
        if not row['types']:continue
        t=CoreTopology(codes[uid])
        sites=sorted(t.optional); pair={v:tuple(sorted(j for _,j in t.optional[v])) for v in sites}
        assert all(i!=j for i,j in pair.values()) and len(set(pair.values()))==len(sites)
        pentagons=sorted({p for e in pair.values() for p in e});pi={p:i for i,p in enumerate(pentagons)}
        edges=[tuple(pi[p] for p in pair[v]) for v in sites]
        key=label([0]*len(pentagons),edges)
        if key not in groups:groups[key]=dict(types=0,cores=[],pentagons=len(pentagons),sites=len(sites),canonical_edges=key[1])
        block=groups[key];block['types']+=row['types'];block['cores'].append(uid)
        pent_count=len(pentagons)
        pos={v:pent_count+i for i,v in enumerate(sites)}
        incidence=[(k,pent_count+j) for j,e in enumerate(edges) for k in e]
        for j,face in enumerate(t.seeds):
            vs=[t.vid[d] for d in face]
            assert len(vs)==len(set(vs))==3
            assert len({p for v in vs for p in pair[v]})==3
            incidence.extend((pos[v],pent_count+len(sites)+j) for v in vs)
        decorated=label([0]*pent_count+[1]*len(sites)+[2]*len(t.seeds),incidence)
        refined[key].add(decorated)
        hist[(len(sites),len(t.seeds))]+=1
    assert sum(v['types'] for v in groups.values())==classification['distinct_closed_PP_types']
    ncores=sum(len(v['cores']) for v in groups.values())
    assert ncores==classification['contributing_cores']
    wheel=next(v for k,v in groups.items() if set(reference)<=set(v['cores']))
    assert wheel['pentagons']==6 and wheel['sites']==10 and sorted(Counter(i for e in wheel['canonical_edges'] for i in e).values())==[3,3,3,3,3,5]
    by_size=sorted(groups.values(),key=lambda v:(-v['types'],v['cores'][0]))
    for k,v in groups.items():v['seed_triangle_graphs']=len(refined[k])
    return dict(scope='All positive Q27 cores; includes only pentagons touching at least one candidate site.',
                source_sha256=checks,positive_cores=ncores,graph_types=len(groups),
                graph_types_with_seed_triangles=sum(map(len,refined.values())),
                controls=list(reference),wheel_size=dict(cores=len(wheel['cores']),types=wheel['types'],seed_triangle_graphs=wheel['seed_triangle_graphs']),
                total_types=sum(r['types'] for r in by_size),classes=by_size)


if __name__=='__main__':
    r=count()
    atomic_json(OUT/'pentagon-contact-graphs.json',r)
    print({k:v for k,v in r.items() if k not in ('classes','source_sha256','controls')})
    print([(x['pentagons'],x['sites'],len(x['cores']),x['types']) for x in r['classes'][:8]])
