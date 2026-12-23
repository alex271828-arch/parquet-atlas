"""Incidence-only necessary edge-port quotient. No metric or polynomial evaluation."""
from collections import Counter, defaultdict
from itertools import combinations


def graph_report(nodes, edges):
    """Undirected multigraph, retaining loops/parallel factors; iterative Tarjan."""
    nodes = sorted(nodes)
    edges = [tuple(e) for e in edges]
    adjacency = {v: [] for v in nodes}
    for i, (a, b) in enumerate(edges):
        if a not in adjacency or b not in adjacency:
            raise ValueError('Graph endpoint outside node set')
        adjacency[a].append((b, i))
        adjacency[b].append((a, i))
    components, unseen = [], set(nodes)
    while unseen:
        todo, found, ids = [min(unseen)], set(), set()
        while todo:
            v = todo.pop()
            if v in found:
                continue
            found.add(v)
            ids.update(i for _, i in adjacency[v])
            todo.extend(w for w, _ in adjacency[v] if w not in found)
        unseen -= found
        components.append(dict(vertices=sorted(found), edges=sorted(ids),
                               cycle_rank=len(ids)-len(found)+1))
    number, low, parent, parent_edge = {}, {}, {}, {}
    child_count, articulation, stack, blocks = Counter(), set(), [], []
    for i, (a, b) in enumerate(edges):
        if a == b:
            blocks.append([i])
    for root in nodes:
        if root in number:
            continue
        number[root] = low[root] = len(number)
        parent[root] = parent_edge[root] = None
        calls = [(root, iter(adjacency[root]))]
        while calls:
            v, iterator = calls[-1]
            try:
                w, eid = next(iterator)
            except StopIteration:
                calls.pop()
                p = parent[v]
                if p is None:
                    if child_count[v] > 1:
                        articulation.add(v)
                else:
                    low[p] = min(low[p], low[v])
                    if low[v] >= number[p]:
                        if parent[p] is not None:
                            articulation.add(p)
                        block = []
                        while True:
                            last = stack.pop()
                            block.append(last)
                            if last == parent_edge[v]:
                                break
                        blocks.append(sorted(block))
                continue
            if w == v or eid == parent_edge[v]:
                continue
            if w not in number:
                child_count[v] += 1
                parent[w], parent_edge[w] = v, eid
                number[w] = low[w] = len(number)
                stack.append(eid)
                calls.append((w, iter(adjacency[w])))
            elif number[w] < number[v]:
                stack.append(eid)
                low[v] = min(low[v], number[w])
        if stack:
            raise AssertionError('Unassigned biconnected edges')
    block_rows = [dict(edges=ids, vertices=sorted({v for i in ids for v in edges[i]}))
                  for ids in sorted(blocks)]
    block_rows += [dict(edges=[], vertices=[v]) for v in nodes if not adjacency[v]]
    if sorted(i for b in block_rows for i in b['edges']) != list(range(len(edges))):
        raise AssertionError('Biconnected edge partition failed')
    return dict(nodes=nodes, edges=[list(e) for e in edges],
                components=components, articulation_vertices=sorted(articulation),
                biconnected_blocks=block_rows,
                vertex_count=len(nodes), edge_count=len(edges),
                cycle_rank=len(edges)-len(nodes)+len(components),
                max_component_vertices=max((len(c['vertices']) for c in components), default=0),
                max_block_vertices=max((len(b['vertices']) for b in block_rows), default=0),
                interpretation='Graph support only; cycle rank and block size are not algebraic dimension or independent equation count')


def quotient(faces):
    """Faces must already pass the selected closed-sphere normalizer.

    Four-valent opposite ports identify literally the same unordered ray pair,
    for arbitrary incident face sizes. No equal-angle identity is imposed.
    """
    vertices = sorted({v for f in faces for v in f})
    edge_faces, links, corners = defaultdict(list), defaultdict(lambda: defaultdict(list)), defaultdict(dict)
    for fi, face in enumerate(faces):
        for i, v in enumerate(face):
            a, b = face[i-1], face[(i+1) % len(face)]
            edge_faces[tuple(sorted((v, b)))].append(fi)
            links[v][a].append(b)
            links[v][b].append(a)
            key = tuple(sorted((a, b)))
            if key in corners[v]:
                raise ValueError('Repeated ray-pair corner; unsupported link')
            corners[v][key] = fi
    edges = sorted(edge_faces)
    if any(len(fs) != 2 for fs in edge_faces.values()):
        raise ValueError('Expected two face uses per edge')
    edge_id = {e: i for i, e in enumerate(edges)}
    parent = list(range(len(edges)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(a, b):
        a, b = find(a), find(b)
        parent[max(a, b)] = min(a, b)

    stars, equalities = [], []
    for v in vertices:
        adj = links[v]
        if len(adj) < 3 or any(len(set(ws)) != 2 or len(ws) != 2 for ws in adj.values()):
            raise ValueError('Unsupported vertex link with fewer than three distinct rays or repeated corner')
        first = min(adj)
        rays = [first, min(adj[first])]
        while True:
            nexts = set(adj[rays[-1]])-{rays[-2]}
            if len(nexts) != 1:
                raise ValueError('Link is not a simple cycle')
            nxt = next(iter(nexts))
            if nxt == first:
                break
            if nxt in rays:
                raise ValueError('Link closes prematurely')
            rays.append(nxt)
        if set(rays) != set(adj):
            raise ValueError('Disconnected vertex link')
        fis = [corners[v][tuple(sorted((a, b)))] for a, b in zip(rays, rays[1:]+rays[:1])]
        ports = [edge_id[tuple(sorted((v, a)))] for a in rays]
        if len(rays) == 4:
            for i in (0, 1):
                union(ports[i], ports[i+2])
                equalities.append(dict(vertex=v, edges=[ports[i], ports[i+2]],
                                       common_ray_pair=sorted((rays[(i-1) % 4], rays[(i+1) % 4]))))
        stars.append(dict(vertex=v, degree=len(rays), rays=rays, corner_faces=fis,
                          corner_sizes=[len(faces[i]) for i in fis], edge_ports=ports))
    groups = defaultdict(list)
    for i in range(len(edges)):
        groups[find(i)].append(i)
    ordered = sorted(groups.values())
    classes = {e: c for c, es in enumerate(ordered) for e in es}
    pins = defaultdict(list)
    for star in stars:
        star['port_classes'] = [classes[e] for e in star['edge_ports']]
        k = star['degree']
        if k == 3:
            for i, cid in enumerate(star['port_classes']):
                fi = corners[star['vertex']][tuple(sorted((star['rays'][(i-1) % k], star['rays'][(i+1) % k])))]
                pins[cid].append(dict(vertex=star['vertex'], edge=star['edge_ports'][i],
                                      face=fi, face_size=len(faces[fi])))
        support, missing = [], []
        for i, j in combinations(range(k), 2):
            gap = i if j == i+1 else j if (i, j) == (0, k-1) else None
            if gap is not None:
                support.append(dict(ray_indices=[i, j], kind='input_angle', face=star['corner_faces'][gap],
                                    face_size=star['corner_sizes'][gap]))
            else:
                middle = [m for m in range(k) if {(m-1) % k, (m+1) % k} == {i, j}]
                if middle:
                    ids = {star['port_classes'][m] for m in middle}
                    if len(ids) != 1:
                        raise AssertionError('Opposite ports lost their equality')
                    support.append(dict(ray_indices=[i, j], kind='port', port_class=ids.pop()))
                else:
                    missing.append([i, j])
        star['gram_off_diagonal_support'] = support
        star['unrepresented_gram_pairs'] = missing
        if k <= 5 and len(support) != k*(k-1)//2:
            raise AssertionError('Local Gram support incomplete at degree <=5')
    class_rows = [dict(id=i, edges=es, pin_sources=pins[i],
                       pin_face_sizes=sorted({p['face_size'] for p in pins[i]})) for i, es in enumerate(ordered)]
    pinned = {i for i in range(len(ordered)) if pins[i]}
    unpinned = set(range(len(ordered)))-pinned
    four = [dict(vertex=s['vertex'], ordered_corner_sizes=s['corner_sizes'],
                 x=s['port_classes'][1], y=s['port_classes'][0],
                 unpinned_arguments=sorted(set(s['port_classes']) & unpinned)) for s in stars if s['degree'] == 4]
    higher = [s for s in stars if s['degree'] >= 5]
    full_edges = [(f['x'], f['y']) for f in four]
    unpinned_edges, unpinned_factor_indices = [], []
    for i, factor in enumerate(four):
        if factor['x'] in unpinned and factor['y'] in unpinned:
            unpinned_edges.append((factor['x'], factor['y']))
            unpinned_factor_indices.append(i)
    full = graph_report(range(len(ordered)), full_edges)
    free = graph_report(unpinned, unpinned_edges)
    free['edge_factor_indices'] = unpinned_factor_indices
    boundary = {p for s in higher for p in s['port_classes']} & unpinned
    for component in free['components']:
        component['higher_star_boundary'] = sorted(set(component['vertices']) & boundary)
    # A simple primal graph of factor support, separate from the multigraph.
    primal_edges = {tuple(sorted(e)) for e in unpinned_edges if e[0] != e[1]}
    for star in higher:
        primal_edges.update(combinations(sorted(set(star['port_classes']) & unpinned), 2))
    primal = graph_report(unpinned, sorted(primal_edges))
    return dict(schema='necessary-edge-port-incidence-v1',
                edges=[dict(id=i, vertices=list(e), faces=edge_faces[e], port_class=classes[i]) for i, e in enumerate(edges)],
                stars=stars, opposite_port_equalities=equalities, classes=class_rows,
                four_valent_factors=four, higher_star_vertices=[s['vertex'] for s in higher],
                pin_conflicts=[r['id'] for r in class_rows if len(r['pin_face_sizes']) > 1],
                uncompressed_stars=[dict(vertex=s['vertex'], degree=s['degree'], missing_ray_pairs=s['unrepresented_gram_pairs'])
                                    for s in higher if s['unrepresented_gram_pairs']],
                four_valent_graph=full, unpinned_four_valent_graph=free, primal_support_graph=primal,
                counts=dict(vertices=len(vertices), edges=len(edges), classes=len(ordered), pinned_classes=len(pinned),
                            unpinned_classes=len(unpinned), vertex_degrees={str(k): v for k, v in sorted(Counter(s['degree'] for s in stars).items())},
                            four_valent_factors=len(four), factor_unpinned_arity={str(k): v for k, v in sorted(Counter(len(f['unpinned_arguments']) for f in four).items())},
                            higher_stars=len(higher), degree5_stars=sum(s['degree'] == 5 for s in higher),
                            degree_above5_stars=sum(s['degree'] > 5 for s in higher)),
                classification_complete=False, realization_count=None,
                scope='Necessary metric support only. No polynomial value, PSD feasibility, dimension, signed reconstruction, properness or closed-kernel decision.')
