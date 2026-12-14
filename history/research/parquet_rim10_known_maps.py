"""Recognize the four realized decagonal families from a closed, angular face map.

Recover the twelve old panels, their dual icosahedron, and the edge bevels.
Rebuild the entire angular map from these decorations to certify membership.
All operations use cyclic corner labels and facet incidences only.
"""
from collections import defaultdict
from functools import cache

import networkx as nx

from parquet_rim10_search_topology import map_code


PENTAGON = (5,) * 5
DECAGON = (10,) * 10
RECTANGLE = (4,) * 4
TRIANGLE = (3,) * 3


def sides(ring):
    return zip(ring, ring[1:] + ring[:1])


def edge(a, b):
    return (a, b) if a < b else (b, a)


def neighbors(faces):
    """List the facet across each side, in the traversal of its polygon."""
    pairs = defaultdict(list)
    for i, (ring, _) in enumerate(faces):
        for a, b in sides(ring):
            pairs[edge(a, b)].append(i)
    if any(len(pair) != 2 for pair in pairs.values()):
        raise ValueError("Expected a closed face-to-face map")
    return [tuple(sum(pairs[edge(a, b)]) - i for a, b in sides(r)) for i, (r, _) in enumerate(faces)]


def cupola(base, cut, first_new):
    """Attach triangular flanks to sides 0,2,... of a decagonal circuit."""
    if cut:
        crown = tuple(range(first_new, first_new+10))
        flanks = [(crown, DECAGON)]
        for k in range(0,10,2):
            j, h = (k+1)%10, (k+2)%10
            flanks.append(((base[k],base[j],crown[j],crown[k]), (3,3,6,6)))
            flanks.append(((base[j],base[h],crown[h],crown[j]), RECTANGLE))
    else:
        crown = tuple(range(first_new, first_new+5))
        flanks = [(crown, PENTAGON)]
        for i in range(5):
            k = 2*i
            j, h = (k+1)%10, (k+2)%10
            flanks.append(((base[k],base[j],crown[i]), TRIANGLE))
            flanks.append(((base[j],base[h],crown[(i+1)%5],crown[i]), RECTANGLE))
    return flanks


@cache
def cupola_disk_code(cut):
    base = tuple(range(10))
    return map_code([*cupola(base,cut,10),(base,tuple(range(-10,0)))], seed=None)


def read_cupola(i, faces, adj, at_vertex):
    """Recover a whole or cut disk and its phase; compare the complete rooted disk."""
    top, word = faces[i]
    cut = word == DECAGON
    triangle_word = [3,3,6,6] if cut else [3,3,3]
    walls = {j for j in adj[i] if faces[j][1] == RECTANGLE}
    if len(walls) != 5:
        return None
    flanks = set().union(*(at_vertex[v] for v in top)) - walls - {i}
    if len(flanks) != 5 or any(sorted(faces[j][1]) != triangle_word for j in flanks):
        return None
    disk = walls | flanks | {i}
    circuit = defaultdict(list)
    across = {}
    for j in walls | flanks:
        boundary = [(a,b,k) for (a,b),k in zip(sides(faces[j][0]),adj[j]) if k not in disk]
        if len(boundary) != 1:
            return None
        a,b,k = boundary[0]
        circuit[a].append(b)
        circuit[b].append(a)
        across[edge(a,b)] = (j in flanks, faces[k][1])
    if len(circuit)!=10 or any(len(two)!=2 for two in circuit.values()):
        return None
    start = min(circuit)
    base = [start, min(circuit[start])]
    while len(base)<10:
        following = next(v for v in circuit[base[-1]] if v!=base[-2])
        if following in base:
            return None
        base.append(following)
    if start not in circuit[base[-1]]:
        return None
    if not across[edge(*base[:2])][0]:
        base = base[1:] + base[:1]
    base = tuple(base)
    # Triangle walls meet original edge remnants on a normal seat. On the
    # gyrated phase of a diminished panel they meet the surrounding pentagons.
    contacts = [across[edge(a,b)] for a,b in sides(base)]
    if [flag for flag,_ in contacts] != [True,False]*5:
        return None
    outside_tri = [w for _,w in contacts[::2]]
    outside_rect = [sorted(w) for _,w in contacts[1::2]]
    if all(w==DECAGON for w in outside_tri) and all(w in ([3,3,3],[3,3,6,6]) for w in outside_rect):
        kind = "ordinary"
    elif all(w==PENTAGON for w in outside_tri) and all(w==list(RECTANGLE) for w in outside_rect):
        kind = "gyrated"
    else:
        return None
    actual = [faces[j] for j in sorted(disk)] + [(base,tuple(range(-10,0)))]
    if map_code(actual, seed=None) != cupola_disk_code(cut):
        return None
    return disk, base, kind, cut


def rebuilt_core(around, deep, beveled):
    """The four facets at a collapsed chord and every angular corner are generated here."""
    ids = {}
    def point(t, e, p):
        # At an unbeveled edge both panels meet one point. At a deep panel its
        # consecutive corner pair coalesces, including when both panels are deep.
        key = (t,p) if p in deep else (t,e,p if e in beveled else None)
        return ids.setdefault(key,len(ids))

    def triangle(p,q,r):
        return tuple(sorted((p,q,r)))

    def compress(vertices, raw_label):
        pieces = []
        for v in vertices:
            if pieces and pieces[-1][0] == v:
                pieces[-1][1] += 1
            else:
                pieces.append([v,1])
        if len(pieces)>1 and pieces[0][0]==pieces[-1][0]:
            pieces[0][1] += pieces.pop()[1]
        return tuple(v for v,_ in pieces), tuple(raw_label//n for _,n in pieces)

    faces, triangles = [], set()
    for p, qs in around.items():
        vertices = []
        for i,q in enumerate(qs):
            t = triangle(p,q,qs[i-1])
            u = triangle(p,q,qs[(i+1)%5])
            triangles.add(t)
            e = edge(p,q)
            vertices.extend((point(t,e,p),point(u,e,p)))
        faces.append(compress(vertices,10))
    for t in sorted(triangles):
        p,q,r = t
        vertices = [point(t,edge(a,b),c) for a,b in ((p,q),(q,r),(r,p)) for c in (a,b)]
        faces.append(compress(vertices,6))
    for p,q in beveled:
        t,u = sorted(t for t in triangles if p in t and q in t)
        e = edge(p,q)
        faces.append(((point(t,e,p),point(u,e,p),point(u,e,q),point(t,e,q)),RECTANGLE))
    return faces


def matches_core(faces, seats, former_center):
    """Reconstruct the decorated dodecahedron, validate its choices, then compare maps."""
    panels = {i for i,(_,w) in enumerate(faces) if w in (PENTAGON,DECAGON)}
    if len(panels) != 12:
        return False
    deep = {i for i in panels if faces[i][1] == PENTAGON}
    around, beveled = {}, set()
    adj = neighbors(faces)
    for p in panels:
        cyclic = []
        for j in adj[p]:
            if faces[j][1] == RECTANGLE:
                if adj[j].count(p)!=1:
                    return False
                q = adj[j][(adj[j].index(p)+2)%4]
                if q not in panels:
                    return False
                beveled.add(edge(p,q))
                cyclic.append(q)
            elif j in panels:
                cyclic.append(j)
        if len(cyclic)!=5 or len(set(cyclic))!=5 or p in cyclic:
            return False
        around[p] = cyclic
    if any(p not in around[q] for p,qs in around.items() for q in qs):
        return False
    graph = nx.Graph(around)
    if not nx.is_isomorphic(graph,nx.icosahedral_graph()):
        return False
    # The cyclic order of the five neighbors is the icosahedral link at p.
    if any(not graph.has_edge(a,b) for qs in around.values() for a,b in sides(qs)):
        return False
    if any(edge(p,q) not in beveled for p in deep for q in around[p]):
        return False
    if any(q in seats or q in deep or edge(p,q) in beveled for p in seats for q in around[p]):
        return False
    if former_center is not None and (seats or former_center not in deep
                                      or not set(around[former_center]) <= deep):
        return False
    return map_code(rebuilt_core(around,deep,beveled),seed=None) == map_code(faces,seed=None)


def known_family(faces):
    """Return the realized family of an angular map, or None if outside all four."""
    faces = [(tuple(r),tuple(w)) for r,w in faces]
    adj = neighbors(faces)
    at_vertex = defaultdict(set)
    for i,(ring,_) in enumerate(faces):
        for v in ring:
            at_vertex[v].add(i)
    removed, bases = set(), []
    for i,(_,word) in enumerate(faces):
        if word not in (PENTAGON,DECAGON):
            continue
        cap = read_cupola(i,faces,adj,at_vertex)
        if cap is not None:
            disk,base,kind,cut = cap
            if removed & disk:
                return None
            removed.update(disk)
            bases.append((base,kind,cut))
    core = [f for i,f in enumerate(faces) if i not in removed]
    seats, rotated = set(), {}
    for base,kind,cut in bases:
        if kind=="ordinary":
            seats.add(len(core))
        else:
            rotated[len(core)] = cut
        core.append((base,DECAGON))
    if len(rotated)>1 or (rotated and seats):
        return None
    adj = neighbors(core)
    flat = [i for i,(_,w) in enumerate(core) if w==DECAGON and any(core[k][1]==PENTAGON for k in adj[i])]
    if not flat:
        if rotated:
            return None
        return "augmented_and_collapsed" if matches_core(core,seats,None) else None
    if len(flat)!=1 or seats:
        return None
    center, = flat
    if rotated and center not in rotated:
        return None
    base = core[center][0]
    contacts = [core[k][1] for k in adj[center]]
    if contacts[0]==PENTAGON:
        contacts,base = contacts[1:]+contacts[:1], base[1:]+base[:1]
    if contacts != [RECTANGLE,PENTAGON]*5:
        return None
    # Reinstall the original phase: its triangles sat on old bevels and its
    # pentagonal top was a deep panel whose five neighbors were all deep.
    source = core[:center] + core[center+1:]
    former_center = len(source)
    source.extend(cupola(base,False,max(at_vertex)+1))
    if not matches_core(source,set(),former_center):
        return None
    if not rotated:
        return "uncapped_diminution"
    return "cut_gyrated_cupola" if rotated[center] else "whole_gyrated_cupola"
