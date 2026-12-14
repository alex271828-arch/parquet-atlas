"""Enumerate host-supported PP maps through embedded loopless multigraphs.

Use --compare-slots or --compare-atlas for independent checks on small scopes.
Unrestricted runs allow unused sites, shared corners, parallel edges and all
sphere embeddings of the support. The host supplies adjacency only.

In a witness, retain every non-perimeter true edge and draw spokes inside
every selected polygon from its center to its corners. Contract one spoke
at every covered vertex, choosing its owner. Other spokes become contacts.
At a site's k-gon, the darts now occupy k consecutive nonempty blocks. A
nonowner has one outgoing contact. If c polygon sectors are selected at an
owned physical vertex of degree D, at least c+1 original edges are perimeter
edges unless c=D. This leaves at most D-2 <= 3 darts (including contacts),
or c-1 <= 2 when c=D. Two or more selected angles imply D<=4.

Opening the polygon sites as disjoint slot cycles lets us bound the number
of links between two of them. There is at most one link per slot pair.
With m links and cycle lengths k,l, their annulus has m regions, of total
boundary length 2m+k+l and of minimum length 3. Thus m<=k+l.
"""
import argparse
from collections import Counter
from itertools import combinations, permutations, product
import json

import networkx as nx

from parquet_host_decorations import ARITY, angle_markings, sphere_faces
from parquet_rigid_host_lifts import boundary, ordered_pair


def markings(host, limit=None):
    """One representative of every connected marked support up to host automorphism."""
    group = list(nx.isomorphism.GraphMatcher(host, host).isomorphisms_iter())
    used_supports = set()
    bound = len(host) if limit is None else min(len(host),limit)
    # A facet needs a physical vertex outside its own supporting plane.
    palette = [k for k in "VRP" if limit is None or ARITY[k] < limit]
    # Each polygon has >=4 slots and a covered vertex accepts at most three,
    # so the number of occupied sites is at most the physical vertex count.
    for size in range(2, bound + 1):
        for sites in combinations(range(len(host)), size):
            if sites in used_supports or not nx.is_connected(host.subgraph(sites)):
                continue
            stabilizer = []
            for g in group:
                image = tuple(sorted(g[v] for v in sites))
                used_supports.add(image)
                if image == sites:
                    stabilizer.append([sites.index(g[v]) for v in sites])
            used = set()
            for row in product(palette, repeat=size):
                if row in used:
                    continue
                used.update(tuple(row[i] for i in perm) for perm in stabilizer)
                pattern = ["-"] * len(host)
                for v, kind in zip(sites, row):
                    pattern[v] = kind
                yield "".join(pattern)


def ribbon_data(rotation):
    """Darts 2e and 2e+1 are mates. Face traversal follows a mate by site rotation."""
    site = {}
    succ = {}
    for v, seq in rotation.items():
        for i, dart in enumerate(seq):
            site[dart] = v
            succ[dart] = seq[(i+1) % len(seq)]
    face = {}
    for start in site:
        d = start
        while d not in face:
            face[d] = start
            d = succ[d ^ 1]
    # Root at each dart of one site. Traversal in a connected ribbon map
    # canonically numbers all darts using the rotation and the edge involution.
    anchor = min(rotation, key=lambda v: (len(rotation[v]), v))
    def rooted(first):
        queue = [first]
        ids = {first: 0}
        code = []
        for d in queue:
            for other in (d ^ 1, succ[d]):
                if other not in ids:
                    ids[other] = len(queue)
                    queue.append(other)
            code.append((site[d], ids[d ^ 1], ids[succ[d]]))
        return tuple(code)
    return face, min(rooted(d) for d in rotation[anchor])


def tree_rotations(tree):
    darts = {v: [] for v in tree}
    for i, (u, v) in enumerate(sorted(ordered_pair(a,b) for a,b in tree.edges)):
        darts[u].append(2*i)
        darts[v].append(2*i+1)
    sites = sorted(tree)
    choices = []
    for v in sites:
        first, *rest = darts[v]
        choices.append([(first, *p) for p in permutations(rest)])
    for rows in product(*choices):
        yield dict(zip(sites, rows))


def multigraphs(active, pattern, vertex_bound):
    """Start from each plane spanning tree and insert links within a common face."""
    minimum = {v: (3 if pattern[v] == "V" else ARITY[pattern[v]]) for v in active}
    maximum = {v: (5 if pattern[v] == "V" else 3*ARITY[pattern[v]]) for v in active}
    pairs = sorted(ordered_pair(u,v) for u,v in active.edges)
    by_pair = {}
    for u, v in pairs:
        a, b = ARITY[pattern[u]], ARITY[pattern[v]]
        by_pair[u,v] = a*b if min(a,b) == 1 else a+b
    # There are L-n contacts. A rim edge is counted at most twice, and
    # each pair of convex selected facets shares at most one rim edge.
    # Euler gives E(primal) <= 3n-6-sum(k-3) over selected polygons.
    slots = sum(ARITY[pattern[v]] for v in active)
    rim_slots = sum(ARITY[pattern[v]] for v in active if pattern[v] != "V")
    needed_contacts = max(0, slots - vertex_bound)
    polygons = sum(pattern[v] != "V" for v in active)
    perimeter = max((rim_slots+1)//2, rim_slots - polygons*(polygons-1)//2)
    extra_sides = rim_slots - 3*polygons
    edge_limit = min(sum(maximum.values())//2,
                     slots - perimeter + min(3*vertex_bound//2, 2*vertex_bound-6-extra_sides))
    if 2*edge_limit < sum(minimum.values()):
        return
    for tree in nx.SpanningTreeIterator(active):
        selected = {ordered_pair(u,v) for u,v in tree.edges}
        multiplicity = Counter(selected)
        allowed = []
        for u,v in pairs:
            # Force this tree to be the lexicographic Kruskal tree of support.
            path = nx.shortest_path(tree,u,v)
            if (u,v) >= max(ordered_pair(a,b) for a,b in zip(path,path[1:])):
                allowed.append((u,v))
        seen = set()
        def grow(rotation, start, edges):
            face, key = ribbon_data(rotation)
            if key in seen:
                return
            seen.add(key)
            enough_slots = all(len(rotation[v]) >= minimum[v] for v in active)
            # Distinct convex facets share at most two vertices. Each contact
            # uses one link and is an outgoing dart of a size-one polygon slot.
            possible_contacts = sum(min(2,m) for (u,v),m in multiplicity.items()
                                    if pattern[u] != "V" and pattern[v] != "V")
            singleton_slots = sum(ARITY[pattern[v]] - max(0,len(rotation[v])-ARITY[pattern[v]]+1)//2
                                  for v in active if pattern[v] != "V")
            if singleton_slots < needed_contacts:
                return
            if enough_slots and possible_contacts >= needed_contacts:
                yield rotation
            if edges >= edge_limit:
                return
            if any(len(rotation[v]) + sum(by_pair[p]-multiplicity[p] for p in allowed[start:] if v in p)
                   < minimum[v] for v in active):
                return
            for j in range(start,len(allowed)):
                u,v = allowed[j]
                if (multiplicity[u,v] >= by_pair[u,v] or len(rotation[u]) >= maximum[u]
                        or len(rotation[v]) >= maximum[v]):
                    continue
                a,b = rotation[u],rotation[v]
                multiplicity[u,v] += 1
                for x,d in enumerate(a):
                    for y,e in enumerate(b):
                        if face[d] != face[e]:
                            continue
                        child = rotation.copy()
                        child[u] = a[:x] + (2*edges,) + a[x:]
                        child[v] = b[:y] + (2*edges+1,) + b[y:]
                        yield from grow(child,j,edges+1)
                multiplicity[u,v] -= 1
        for rotation in tree_rotations(tree):
            yield from grow(rotation,0,len(selected))


def cyclic_blocks(darts, kind):
    if kind == "V":
        yield (darts,)
        return
    for starts in combinations(range(len(darts)), ARITY[kind]):
        ends = (*starts[1:], len(darts) + starts[0])
        if max(b-a for a,b in zip(starts,ends)) <= 3:
            doubled = darts + darts
            yield tuple(doubled[a:b] for a,b in zip(starts,ends))


def layouts(rotation, pattern, limit):
    sites = sorted(rotation)
    for local in product(*(cyclic_blocks(rotation[v], pattern[v]) for v in sites)):
        at = {}
        slots = []
        size = []
        for v,blocks in zip(sites,local):
            for j,darts in enumerate(blocks):
                slot = len(slots)
                slots.append((v,j))
                size.append(len(darts))
                at.update((d,slot) for d in darts)
        edges = [(at[d], at[d ^ 1]) for d in range(0,len(at),2)]
        if len({ordered_pair(a,b) for a,b in edges}) != len(edges):
            continue
        menus = []
        for a,b in edges:
            choices = []
            if pattern[slots[a][0]] != "V" and pattern[slots[b][0]] != "V":
                for source,dest in ((a,b),(b,a)):
                    if size[source] == 1 and size[dest] <= 2:
                        choices.append((source,dest))
            menus.append(choices)
        possible = [0]*(len(edges)+1)
        for i in range(len(edges)-1,-1,-1):
            possible[i] = possible[i+1] + bool(menus[i])
        owner = list(range(len(slots)))
        incoming = [0]*len(slots)
        true = []
        def assign(i, n):
            if n - possible[i] > limit or n < 4:
                return
            if i == len(edges):
                groups = {}
                for s,t in enumerate(owner):
                    groups.setdefault(t,[]).append(slots[s])
                if any(len(b) != len({v for v,j in b}) for b in groups.values()):
                    return
                ids = {s:i for i,s in enumerate(groups)}
                vertices = [ids[x] for x in owner]
                rims = {v:[vertices[s] for s,(u,j) in enumerate(slots) if u==v]
                        for v in sites if pattern[v] != "V"}
                extra = [ordered_pair(vertices[a],vertices[b]) for a,b in true]
                if (len(set(extra)) != len(extra) or any(a==b for a,b in extra)
                        or any(len(set(seq))!=len(seq) for seq in rims.values())):
                    return
                keys = {frozenset(boundary(seq)):pattern[v] for v,seq in rims.items()}
                if len(keys) != len(rims):
                    return
                perim = set().union(*keys)
                if not perim.isdisjoint(extra):
                    return
                g = nx.Graph()
                g.add_nodes_from(range(n))
                g.add_edges_from(perim)
                g.add_edges_from(extra)
                if any(d<3 or d>5 for _,d in g.degree()):
                    return
                faces = sphere_faces(g)
                if faces is not None:
                    for facets in angle_markings(faces,keys,n):
                        yield dict(site_types=pattern, blocks=list(groups.values()),
                                   owners=[slots[t][0] for t in groups], facets=facets)
                return
            true.append(edges[i])
            yield from assign(i+1,n)
            true.pop()
            for a,b in menus[i]:
                if owner[a] != a or incoming[a] or owner[b] != b or incoming[b] >= 2:
                    continue
                owner[a] = b
                incoming[b] += 1
                yield from assign(i+1,n-1)
                incoming[b] -= 1
                owner[a] = a
        yield from assign(0,len(slots))


def ribbon_decorations(host, site_types=None, max_vertices=None):
    """Enumerate angular witnesses, with optional exact site marking and vertex bound."""
    if set(host) != set(range(len(host))) or not 4 <= len(host) <= 12:
        raise ValueError("expected numbered host on 4..12 sites")
    if site_types is not None and (len(site_types) != len(host) or set(site_types) - set(ARITY)):
        raise ValueError("invalid exact site pattern")
    for pattern in ([site_types] if site_types is not None else markings(host,max_vertices)):
        active = host.subgraph([v for v in host if pattern[v] != "-"]).copy()
        if len(active) < 2 or not nx.is_connected(active):
            continue
        n = sum(ARITY[pattern[v]] for v in active)
        limit = n if max_vertices is None else min(n,max_vertices)
        polygons = [v for v in active if pattern[v] != "V"]
        shared_bound = 2*active.subgraph(polygons).number_of_edges()
        if (limit < 4 or any(ARITY[pattern[v]] >= limit for v in polygons) or n-shared_bound > limit
                or pattern.count("V") + (n-pattern.count("V")+2)//3 > limit):
            continue
        for rotation in multigraphs(active,pattern,limit):
            yield from layouts(rotation,pattern,limit)


def main():
    from parquet_decode_host import check_decoration, fingerprint, parse_host, project_code
    from parquet_host_decorations import angular_decorations
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("host")
    parser.add_argument("--site-types")
    parser.add_argument("--max-vertices",type=int)
    compare = parser.add_mutually_exclusive_group()
    compare.add_argument("--compare-slots", action="store_const", const="slots", dest="compare")
    compare.add_argument("--compare-atlas", action="store_const", const="atlas", dest="compare",
                         help="check the canonical IDs against the complete graph atlas through order 7")
    args = parser.parse_args()
    host = parse_host(args.host)
    def census(records):
        ids = set()
        raw = 0
        for row in records:
            raw += 1
            uid = fingerprint(project_code(row["facets"]))
            if uid not in ids:
                check_decoration(host,row)
                ids.add(uid)
        return ids,raw
    ids,raw = census(ribbon_decorations(host,args.site_types,args.max_vertices))
    result = dict(angular_types=len(ids),ribbon_witnesses=raw)
    if args.compare:
        other,n = census(angular_decorations(host,args.site_types,args.max_vertices,strategy=args.compare))
        if other != ids:
            raise ValueError(f"missing {len(other-ids)}; extra {len(ids-other)}")
        label = "slot" if args.compare == "slots" else "atlas"
        result[f"independent_{label}_witnesses"] = n
    print(json.dumps(result))


if __name__ == "__main__":
    main()
