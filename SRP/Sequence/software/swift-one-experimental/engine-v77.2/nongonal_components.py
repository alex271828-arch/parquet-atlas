"""Combinatorial hints for a two-component realization cover.

Nontriangular faces connected by shared vertices define initial vertex sets.
A remaining vertex is absorbed only when all its unit-edge neighbours already
belong to one set. We accept exactly two disjoint induced components covering
all input vertices. No rigidity or finite enumerability follows from discovery.
This helper does not choose a route or alter existing planning decisions.
"""
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
import structural


def digest(value):return sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()

def cyclic_key(face):
    t=tuple(face);back=t[::-1]
    return min(*(t[i:]+t[:i]for i in range(len(t))),*(back[i:]+back[:i]for i in range(len(t))))

def candidate(faces):
    faces=[list(f)for f in faces];data=structural.prepare(faces)
    edge_neighbors={v:set()for v in data['vertices']}
    for face in faces:
        for a,b in zip(face,face[1:]+face[:1]):edge_neighbors[a].add(b);edge_neighbors[b].add(a)
    polygons=[set(f)for f in faces if len(f)>3]
    if not polygons:return None
    groups=[]
    for polygon in polygons:
        merged=set(polygon);separate=[]
        for group in groups:
            if group&merged:merged.update(group)
            else:separate.append(group)
        # A merge can connect a group visited before the connecting group.
        changed=True
        while changed:
            changed=False;rest=[]
            for group in separate:
                if group&merged:merged.update(group);changed=True
                else:rest.append(group)
            separate=rest
        groups=separate+[merged]
    if len(groups)!=2:return None
    groups.sort(key=lambda s:tuple(sorted(s)));all_vertices=set(data['vertices']);absorbed=[]
    while True:
        remaining=all_vertices-set().union(*groups);additions=[]
        for v in sorted(remaining):
            neighbors=edge_neighbors[v]
            owners=[i for i,g in enumerate(groups)if neighbors and neighbors<=g]
            if len(owners)==1:additions.append((v,owners[0]))
        if not additions:break
        for v,i in additions:groups[i].add(v);absorbed.append(dict(vertex=v,component=i))
    if groups[0]&groups[1]or set().union(*groups)!=all_vertices:return None
    components=[];owned=set()
    for group in groups:
        ids=[i for i,f in enumerate(faces)if set(f)<=group]
        if not ids or set().union(*(set(faces[i])for i in ids))!=group:return None
        owned.update(ids);components.append(dict(vertices=sorted(group),face_ids=ids,
            face_indices=ids,faces=[faces[i]for i in ids]))
    crossing=sorted(set(range(len(faces)))-owned)
    if not crossing:return None
    return dict(discovery_method='nongonal_connected_components_with_neighbor_absorption_v1',
        components=components,crossing_faces=crossing,absorbed=absorbed,
        input_face_sha256=digest(faces),scope='Combinatorial candidate only; complete component covers, all relative assemblies and full-body admissibility are still required')


def cyclic_isomorphism(source_faces,target_faces):
    """One explicitly checked cyclic face-list isomorphism, or None.

    A single fixed bijection transports every labeled realization; there is no
    quotient by graph automorphisms. Checkpoint identities are never relabeled.
    """
    import networkx as nx
    def graph(faces):
        g=nx.Graph()
        for i,f in enumerate(faces):
            node=('face',i);g.add_node(node,color=('face',len(f)))
            for a,b in zip(f,f[1:]+f[:1]):
                edge=('edge',*sorted((a,b)));g.add_node(edge,color=('edge',))
                g.add_edge(node,edge)
                for v in(a,b):g.add_node(('vertex',v),color=('vertex',));g.add_edge(edge,('vertex',v))
        return g
    left=graph(source_faces);right=graph(target_faces)
    match=nx.algorithms.isomorphism.GraphMatcher(left,right,node_match=lambda a,b:a['color']==b['color'])
    if not match.is_isomorphic():return None
    raw=match.mapping;vertices={n[1]:m[1]for n,m in raw.items()if n[0]=='vertex'};faces={n[1]:m[1]for n,m in raw.items()if n[0]=='face'}
    if len(vertices)!=len(set(vertices.values())):raise ArithmeticError('Non-bijective vertex map')
    transformed=[[vertices[v]for v in f]for f in source_faces]
    if Counter(map(cyclic_key,transformed))!=Counter(map(cyclic_key,target_faces)):
        raise ArithmeticError('Graph map failed explicit cyclic-face validation')
    for i,j in faces.items():
        if cyclic_key(transformed[i])!=cyclic_key(target_faces[j]):raise ArithmeticError('Face map mismatch')
    return dict(vertex_map=vertices,face_map=faces,source_face_sha256=digest(source_faces),
        target_face_sha256=digest(target_faces),equivalence='Fixed labels modulo all Euclidean isometries; reflected relative placements must remain')
