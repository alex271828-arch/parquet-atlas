"""Exhaust the icosahedron's singleton-only site patterns, including unused sites.

Each face of the primal is then a triangle or quadrilateral. If a host vertex
is unused, the containing primal face has a boundary of at most four vertices.
There is a primal vertex outside its boundary: a simple 3-connected plane
graph cannot have all its vertices on a single face (it would be outerplanar).
The boundary would separate two host vertices, contradicting 5-connectivity.

With every site used, each quadrilateral has one omitted icosahedral diagonal;
the two incident triangles belong to no other quadrilateral. Thus the edge
omissions are exactly matchings of the dual dodecahedron, subject to retaining
3-connectivity. Different matchings, even unrelated by a host symmetry, may
represent isomorphic primal graphs. Canonical primal graph certificates remove
these duplicates. The complete order-12 PP type list then decides which marked
types occur on these graphs. No physical planar graph generator is used here.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import networkx as nx
import pynauty

from parquet_decode_host import check_decoration, fingerprint, parse_host, polygon_kind, project_code
from parquet_host_decorations import sphere_faces
from parquet_icosa_archive import source_maps, ARCHIVE

OUT=Path(__file__).resolve().parents[1]/'output/parquet-host-decoder'


def certificate(g):
    n=len(g)
    return pynauty.certificate(pynauty.Graph(n,adjacency_dict={v:list(g[v]) for v in range(n)}))


def masks(adj,edge_index):
    def extend(vertices,mask):
        if not vertices:
            yield mask
            return
        bit=vertices & -vertices
        i=bit.bit_length()-1
        rest=vertices ^ bit
        yield from extend(rest,mask)
        for j in adj[i]:
            if rest & (1<<j):
                yield from extend(rest ^ (1<<j), mask | (1<<edge_index[i,j]))
    yield from extend((1<<len(adj))-1,0)


def position_orbits(ico,edge_list):
    index={e:i for i,e in enumerate(edge_list)}
    result=[]
    for p in nx.algorithms.isomorphism.GraphMatcher(ico,ico).isomorphisms_iter():
        result.append(tuple(1<<index[tuple(sorted((p[v],p[w])))] for v,w in edge_list))
    if len(result)!=120:
        raise ValueError('incorrect icosahedral symmetry group')
    return result


def enumerate_graphs(ico):
    faces=sphere_faces(ico)
    if len(faces)!=20 or any(len(f)!=3 for f in faces):
        raise ValueError('invalid host faces')
    edge_list=sorted(tuple(sorted(e)) for e in ico.edges())
    adj=[[] for _ in faces]
    edge_index={}
    for i,face in enumerate(faces):
        for j in range(i):
            shared=tuple(sorted(set(faces[j]) & set(face)))
            if len(shared)==2:
                adj[i].append(j)
                adj[j].append(i)
                edge_index[i,j]=edge_index[j,i]=edge_list.index(shared)
    transforms=position_orbits(ico,edge_list)
    seen=set()
    labelled, relative, rejected, ordinals=Counter(),Counter(),Counter(),Counter()
    representatives={}
    for mask in masks(adj,edge_index):
        q=mask.bit_count()
        labelled[q]+=1
        if mask in seen:
            continue
        positions=[i for i in range(30) if mask & (1<<i)]
        for p in transforms:
            seen.add(sum(p[i] for i in positions))
        relative[q]+=1
        g=ico.copy()
        removed=[edge_list[i] for i in positions]
        g.remove_edges_from(removed)
        if nx.node_connectivity(g)<3:
            rejected[q]+=1
            continue
        key=certificate(g)
        if key not in representatives:
            representatives[key]=(g,removed)
            ordinals[q]+=1
    if len(seen)!=sum(labelled.values()):
        raise ValueError('matching orbit enumeration disagrees with raw count')
    return representatives,dict(labelled_matchings=labelled,host_orbits=relative,
                                rejected_for_connectivity=rejected,unrooted_primal_graphs=ordinals)


def classify(ico,representatives,census):
    source=json.loads(census.read_text())
    if source['vertices']!=12 or source['pending']!=0 or source['realized']!=len(source['types']):
        raise ValueError('an exhausted physical order-12 census is required')
    types=set(source['types'])
    found=set()
    results={}
    with ZipFile(ARCHIVE) as archive:
        for _,uid,facets in source_maps(archive):
            if uid not in types:
                continue
            found.add(uid)
            g=nx.Graph()
            for face,_ in facets:
                nx.add_cycle(g,face)
            key=certificate(g)
            if key not in representatives:
                continue
            template,removed=representatives[key]
            image=next(nx.algorithms.isomorphism.GraphMatcher(g,template).isomorphisms_iter())
            lifted=[([image[v] for v in face],angles) for face,angles in facets]
            witness=dict(site_types='V'*12,blocks=[[(s,0)] for s in range(12)],
                         owners=list(range(12)),facets=lifted)
            check_decoration(ico,witness)
            if fingerprint(project_code(lifted))!=uid:
                raise ValueError('map ID changed under relabelling')
            results[uid]=dict(removed_host_edges=removed,
                              face_counts=Counter(polygon_kind(w) for _,w in lifted),**witness)
    if types!=found:
        raise ValueError('some realized types were unavailable for topology comparison')
    return results


def angular_screen(ico,representatives,positive_ids):
    """Decorate the graphs obtained by deleting host edges, in host rotation."""
    from parquet_host_shell_screen import HERE,config
    from parquet_host_shell_survivors import compatible,facets_for,groups,vertex_stars
    ok,rotation=nx.check_planarity(ico)
    assert ok
    data=bytearray()
    for graph,_ in representatives.values():
        data.append(12)
        for v in range(12):
            data.extend(w+1 for w in rotation.neighbors_cw_order(v) if graph.has_edge(v,w))
            data.append(0)
    with TemporaryDirectory() as d:
        folder=Path(d)
        binary=folder/'screen'
        subprocess.run(['c++','-O3','-std=c++17',str(HERE/'parquet_host_shell_screen.cpp'),
                        str(HERE/'parquet_icosa_archive.cpp'),'-o',str(binary)],check=True)
        setup=folder/'config'
        setup.write_text(config(ico))
        path=folder/'angular'
        result=subprocess.run([str(binary),str(setup),str(path)],input=data,capture_output=True,check=True)
        counts=json.loads(result.stdout)
        if counts['graphs']!=len(representatives) or counts['no_host_after_screens']!=0:
            raise ValueError('host-derived graph failed its guaranteed placement')
        ids=set()
        higher_link_failures=0
        raw=0
        with path.open() as stream:
            for rings,marks in groups(stream):
                stars=vertex_stars(rings)
                for word in marks:
                    facets=facets_for(rings,word)
                    raw+=1
                    if not compatible(stars,facets):
                        higher_link_failures+=1
                        continue
                    ids.add(fingerprint(project_code(facets)))
    if raw!=counts['retained_labelled_markings'] or not positive_ids <= ids:
        raise ValueError('angular stream lost a valid singleton-only type')
    return dict(**counts,incompatible_higher_links=higher_link_failures,unrooted_after_higher_links=len(ids),
                all_realized_ids_recovered=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--census',type=Path,default=OUT/'icosahedron-order-twelve-frontier.json')
    p.add_argument('-o','--output',type=Path,default=OUT/'icosahedron-singletons.json')
    a=p.parse_args()
    ico=parse_host('icosahedron')
    reps,counters=enumerate_graphs(ico)
    types=classify(ico,reps,a.census)
    angular=angular_screen(ico,reps,set(types))
    totals={k:sum(v.values()) for k,v in counters.items()}
    report=dict(scope='All singleton-only site patterns on the icosahedron, including unused sites.',
                counts_by_number_of_quadrilaterals=counters,totals=totals,
                geometry_source=a.census.name,realized=len(types),types=types,enumeration_exhausted=True,
                host_derived_angular_enumeration=angular)
    a.output.write_text(json.dumps(report,sort_keys=True,indent=2)+'\n')
    print(json.dumps(dict(**totals,realized=len(types),angular=angular)))


if __name__=='__main__':
    main()
