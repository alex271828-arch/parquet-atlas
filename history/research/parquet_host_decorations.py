"""Enumerate possible five-face PP facet maps supported by a triangulation.

Each yielded map carries a site/slot/owner encoding. Host edges are optional
and may represent several surviving edges or corner contacts. The slot search
works for any permitted size. For a bound of at most seven physical vertices,
the faster atlas search visits every unlabelled graph in that range, finds
its sphere faces, and checks for an actual encoding in the specified host.
The two searches enumerate the same angle-marked types, with possibly
different witnesses and multiplicities. Both leave realization to the caller.
"""

from collections import Counter
from contextlib import contextmanager
from itertools import combinations, permutations, product

from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import networkx as nx

from parquet_rigid_host_lifts import boundary, ordered_pair


ARITY = {"P": 5, "R": 4, "V": 1, "-": 0}
QUAD_ANGLES = [(90,) * 4] + [
    tuple(120 if j in obtuse else 60 for j in range(4))
    for obtuse in combinations(range(4), 2)
]


def sphere_faces(graph):
    if len(graph) < 4 or min(dict(graph.degree()).values()) < 3:
        return None
    planar, embedding = nx.check_planarity(graph)
    if not planar or nx.node_connectivity(graph) < 3:
        return None
    seen = set()
    faces = [embedding.traverse_face(u, v, seen)
             for u in embedding for v in embedding[u] if (u, v) not in seen]
    return faces if all(3 <= len(face) <= 5 for face in faces) else None


def angle_markings(faces, selected, n, allow_new_pentagons=False):
    """Try all corner words. Selected keys are unoriented boundary edge sets."""
    face_keys = [frozenset(boundary(face)) for face in faces]
    if not set(selected).issubset(face_keys):
        return
    menus = []
    for face, key in zip(faces, face_keys):
        if key in selected:
            angle = 108 if selected[key] == "P" else 90
            menus.append([(angle,) * len(face)])
        elif len(face) == 3:
            menus.append([(60,) * 3])
        elif len(face) == 4:
            menus.append(QUAD_ANGLES)
        elif allow_new_pentagons:
            menus.append([(108,) * 5])
        else:
            return

    markings = [None] * len(faces)
    # Fixed words first, so positive curvature prunes variable faces early.
    order = sorted(range(len(faces)), key=lambda i: len(menus[i]))
    total = [0] * n
    largest = [0] * n

    def assign(k):
        if k == len(order):
            if all(2 * largest[v] < total[v] for v in range(n)):
                yield list(zip(faces, markings))
            return
        i = order[k]
        face = faces[i]
        before = [largest[v] for v in face]
        for word in menus[i]:
            if any(total[v] + a >= 360 for v, a in zip(face, word)):
                continue
            for v, a in zip(face, word):
                total[v] += a
                largest[v] = max(largest[v], a)
            markings[i] = word
            yield from assign(k + 1)
            for v, a, old in zip(face, word, before):
                total[v] -= a
                largest[v] = old

    yield from assign(0)


def corner_layouts(kinds, limit):
    """Attach each polygon cyclically to current vertices or new ones.

    New vertex names have no significance. Rotations and reflections of
    the slots of a single polygon can be identified before attaching it.
    Distinct convex facets have at most a common side or a common vertex.
    """
    polygons = [s for s, k in enumerate(kinds) if k in "PR"]
    singles = [s for s, k in enumerate(kinds) if k == "V"]
    rings = {}
    blocks = []

    def attach(i):
        if i == len(polygons):
            if len(blocks) + len(singles) <= limit:
                yield (dict(rings), tuple(tuple(b) for b in blocks)
                       + tuple(((s, 0),) for s in singles))
            return
        site = polygons[i]
        k = ARITY[kinds[site]]
        available = [v for v, block in enumerate(blocks) if len(block) < 3]
        # The new polygon shares at most two corners with each older polygon.
        for old_count in range(min(k, len(available), 2 * i) + 1):
            if len(blocks) + len(singles) + k - old_count > limit:
                continue
            for vertices in combinations(available, old_count):
                hits = {s: set(vertices).intersection(ring) for s, ring in rings.items()}
                if any(len(pair) > 2 or (len(pair) == 2 and tuple(sorted(pair)) not in boundary(rings[s]))
                       for s, pair in hits.items()):
                    continue
                # Generate a cycle of old vertex IDs and indistinguishable new slots.
                # The smallest old vertex is at position zero. Keep one orientation.
                if not vertices:
                    patterns = [(-1,) * k]
                else:
                    patterns = ring_patterns(k, vertices)
                for pattern in patterns:
                    old_edges = {ordered_pair(pattern[j-1], x) for j, x in enumerate(pattern)
                                 if x >= 0 and pattern[j-1] >= 0}
                    if any(len(pair) == 2 and tuple(sorted(pair)) not in old_edges for pair in hits.values()):
                        continue
                    ring = []
                    start = len(blocks)
                    for j, v in enumerate(pattern):
                        if v == -1:
                            v = len(blocks)
                            blocks.append([])
                        blocks[v].append((site, j))
                        ring.append(v)
                    rings[site] = tuple(ring)
                    yield from attach(i + 1)
                    del rings[site]
                    for v in ring:
                        blocks[v].pop()
                    del blocks[start:]

    yield from attach(0)


def ring_patterns(k, vertices):
    for occupied in combinations(range(1, k), len(vertices)-1):
        for values in permutations(vertices[1:]):
            row = [-1] * k
            row[0] = vertices[0]
            for j, v in zip(occupied, values):
                row[j] = v
            if row[1:] <= row[:0:-1]:
                yield tuple(row)


def primal_edges(host, kinds, rings, groups, owners):
    """All allowed original edge sets; polygon perimeters are compulsory."""
    n = len(groups)
    if n < 4:
        return
    perimeter = set().union(*(boundary(ring) for ring in rings.values()))
    degree = [0] * n
    caps = []
    for block in groups:
        angles = [108 if kinds[s] == "P" else 90 for s in block if kinds[s] != "V"]
        caps.append(min(5, len(angles) + (359 - sum(angles)) // 60))
    for u, v in perimeter:
        degree[u] += 1
        degree[v] += 1
    if any(d > c for d, c in zip(degree, caps)):
        return
    # A chord of a convex face cannot be an original edge of the polyhedron.
    edges = [(u, v) for u, v in combinations(range(n), 2)
             if (u, v) not in perimeter and degree[u] < caps[u] and degree[v] < caps[v]
             and groups[u].isdisjoint(groups[v])
             and host.has_edge(owners[u], owners[v])]
    # At most 30 host edges, with up to 5*5 endpoint choices apiece.
    available = [0] * n
    for u, v in edges:
        available[u] += 1
        available[v] += 1
    if any(d+a < 3 for d, a in zip(degree, available)):
        return
    chosen = set(perimeter)

    def choose(i):
        if len(chosen) > 3*n - 6:
            return
        if i == len(edges):
            yield tuple(chosen)
            return
        u, v = edges[i]
        available[u] -= 1
        available[v] -= 1
        if degree[u] < caps[u] and degree[v] < caps[v]:
            degree[u] += 1
            degree[v] += 1
            chosen.add((u, v))
            yield from choose(i+1)
            chosen.remove((u, v))
            degree[u] -= 1
            degree[v] -= 1
        if degree[u] + available[u] >= 3 and degree[v] + available[v] >= 3:
            yield from choose(i+1)
        available[u] += 1
        available[v] += 1

    yield from choose(0)


def decorate_layout(host, kinds, rings, blocks):
    """Expand a corner layout produced by corner_layouts using all eligible owners."""
    groups = [frozenset(s for s, _ in b) for b in blocks]
    menus = [[s for s in sorted(group) if all(s == t or host.has_edge(s, t) for t in group)]
             for group in groups]
    selected = {frozenset(boundary(r)): kinds[s] for s, r in rings.items()}
    for owners in product(*menus):
        for edges in primal_edges(host, kinds, rings, groups, owners):
            primal = nx.Graph()
            primal.add_nodes_from(range(len(blocks)))
            primal.add_edges_from(edges)
            faces = sphere_faces(primal)
            if faces is None:
                continue
            for facets in angle_markings(faces, selected, len(blocks)):
                yield dict(site_types=kinds, blocks=blocks, owners=owners, facets=facets)



def slot_decorations(host, kinds, limit):
    for rings, blocks in corner_layouts(kinds, limit):
        yield from decorate_layout(host, kinds, rings, blocks)


def site_embedding(host, pattern, site_kinds, links):
    """Find one injective edge-preserving placement, including prescribed types."""
    neighbors = [set() for _ in site_kinds]
    for a, b in links:
        neighbors[a].add(b)
        neighbors[b].add(a)
    targets = [[v for v in host if (pattern is None or pattern[v] == k)
                and host.degree(v) >= len(neighbors[s])]
               for s, k in enumerate(site_kinds)]
    order = sorted(range(len(site_kinds)), key=lambda s: (len(targets[s]), -len(neighbors[s])))
    image = {}
    used = set()

    def place(i):
        if i == len(order):
            return dict(image)
        s = order[i]
        for v in targets[s]:
            if v in used or any(not host.has_edge(v, image[t]) for t in neighbors[s] if t in image):
                continue
            image[s] = v
            used.add(v)
            result = place(i+1)
            if result is not None:
                return result
            used.remove(v)
            del image[s]
        return None

    return place(0)


def selected_encoding(host, faces, pentagons, rectangles, pattern=None):
    """Attach a specified polygon cover to the host and find legal corner owners."""
    n = 1 + max(v for face in faces for v in face)
    kinds = ["P"] * len(pentagons) + ["R"] * len(rectangles)
    blocks = [[] for _ in range(n)]
    perimeter = set()
    for s, i in enumerate((*pentagons, *rectangles)):
        perimeter.update(boundary(faces[i]))
        for j, v in enumerate(faces[i]):
            blocks[v].append((s, j))
    for b in blocks:
        if len(b) > 3:
            return None
        if not b:
            b.append((len(kinds), 0))
            kinds.append("V")
    if len(kinds) > len(host) or (pattern is not None and Counter(kinds) != Counter(pattern.replace("-", ""))):
        return None
    remaining = set().union(*(boundary(face) for face in faces)) - perimeter
    groups = [tuple(s for s, _ in b) for b in blocks]
    for owners in product(*groups):
        links = {ordered_pair(s, t) for s, block in zip(owners, groups)
                 for t in block if s != t}
        links.update(ordered_pair(owners[u], owners[v]) for u, v in remaining)
        image = site_embedding(host, pattern, kinds, links)
        if image is not None:
            label = ["-"] * len(host)
            for s, k in enumerate(kinds):
                label[image[s]] = k
            return dict(site_types="".join(label),
                        blocks=[[(image[s], j) for s, j in b] for b in blocks],
                        owners=[image[s] for s in owners])
    return None


def find_encoding(host, facets, pattern=None):
    """Find one encoding of this labelled angular map, allowing every rectangle set."""
    faces = [ring for ring, _ in facets]
    pentagons = [i for i, face in enumerate(faces) if len(face) == 5]
    rectangles = [i for i, (_, word) in enumerate(facets) if tuple(word) == (90,) * 4]
    if pattern is not None and pattern.count("P") != len(pentagons):
        return None
    counts = (range(min(len(rectangles), len(host)-len(pentagons))+1) if pattern is None
              else [pattern.count("R")])
    for count in counts:
        for subset in combinations(rectangles, count):
            witness = selected_encoding(host, faces, pentagons, subset, pattern)
            if witness is not None:
                return dict(witness, facets=facets)
    return None


def graph_decorations(graphs, host, pattern, limit):
    for graph in graphs:
        n = len(graph)
        if not 4 <= n <= limit or max(dict(graph.degree()).values()) > 5:
            continue
        faces = sphere_faces(graph)
        if faces is None:
            continue
        if pattern is None:
            for facets in angle_markings(faces, {}, n, allow_new_pentagons=True):
                witness = find_encoding(host, facets)
                if witness is not None:
                    yield witness
            continue
        # With a prescribed site pattern select the polygon rims first. Their
        # incidence and every surviving edge can be checked before angle choices.
        pentagons = [i for i, f in enumerate(faces) if len(f) == 5]
        quads = [i for i, f in enumerate(faces) if len(f) == 4]
        if len(pentagons) != pattern.count("P"):
            continue
        for rectangles in combinations(quads, pattern.count("R")):
            witness = selected_encoding(host, faces, pentagons, rectangles, pattern)
            if witness is None:
                continue
            selected = {frozenset(boundary(faces[i])): "P" if i in pentagons else "R"
                        for i in (*pentagons, *rectangles)}
            for facets in angle_markings(faces, selected, n):
                yield dict(witness, facets=facets)


@contextmanager
def plantri_binary(executable):
    if executable is not None or shutil.which("plantri"):
        yield str(executable) if executable is not None else "plantri"
        return
    # The source distributed with the project supports up to 64 vertices.
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / "plantri"
        source = Path(__file__).resolve().parent / "vendor/plantri55/plantri.c"
        subprocess.run(["cc", "-O3", str(source), "-o", str(binary)], check=True)
        yield str(binary)


def plantri_graphs(limit, executable=None):
    """Generate all simple 3-connected plane graphs with facial size ≤5."""
    with plantri_binary(executable) as program:
        for n in range(4, limit + 1):
            command = [program, "-p", "-c3", "-m3", "-f5", "-g", str(n)]
            # Stderr contains the command and final count, not graph data.
            with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE) as process:
                try:
                    for line in process.stdout:
                        yield nx.from_graph6_bytes(line.strip())
                    diagnostic = process.stderr.read().decode()
                    if process.wait() != 0:
                        raise RuntimeError("plantri failed: " + diagnostic)
                finally:
                    if process.poll() is None:
                        process.terminate()


def angular_decorations(host, site_types=None, max_vertices=None, *, strategy="auto", plantri=None):
    """Yield angle-marked sphere maps with their encoding in this specific host.

    Hosts have integer site IDs 0..n-1. The optional exact site pattern has
    letters P, R, V and '-' (unused). The optional bound counts ORIGINAL
    vertices, after identifying polygon corners. 'slots' always expands site
    decorations directly; 'atlas' is the alternative finite search for <=7.
    'plantri' independently generates all eligible primal graphs up to the
    bound, using the supplied binary, PATH or the project's vendored C source.
    """
    order = len(host)
    if not 4 <= order <= 12 or set(host) != set(range(order)):
        raise ValueError("host must have 4 to 12 vertices numbered from zero")
    if host.is_directed() or host.is_multigraph() or nx.number_of_selfloops(host):
        raise ValueError("host must be an undirected simple graph")
    if host.number_of_edges() != 3*order-6 or not nx.check_planarity(host)[0]:
        raise ValueError("host must be a sphere triangulation")
    if site_types is not None:
        if len(site_types) != order or set(site_types) - set(ARITY):
            raise ValueError("use one of P,R,V,- at every host site")
        site_types = "".join(site_types)
    if max_vertices is not None and (isinstance(max_vertices, bool) or not isinstance(max_vertices, int)
                                     or max_vertices < 0):
        raise ValueError("max_vertices must be a nonnegative integer")
    slot_bound = 5*order if site_types is None else sum(ARITY[k] for k in site_types)
    limit = slot_bound if max_vertices is None else min(slot_bound, max_vertices)
    if strategy not in {"auto", "atlas", "slots", "plantri", "ribbons"}:
        raise ValueError("unknown enumeration strategy")
    if strategy == "atlas" and limit > 7:
        raise ValueError("the complete graph atlas ends at seven vertices")
    if limit < 4:
        return
    if strategy == "ribbons":
        from parquet_host_ribbons import ribbon_decorations
        yield from ribbon_decorations(host, site_types, limit)
        return
    if strategy == "atlas" or (strategy == "auto" and limit <= 7):
        yield from graph_decorations(nx.graph_atlas_g(), host, site_types, limit)
        return
    if strategy == "plantri":
        yield from graph_decorations(plantri_graphs(limit, plantri), host, site_types, limit)
        return
    patterns = [site_types] if site_types is not None else product("-VRP", repeat=order)
    for pattern in patterns:
        kinds = "".join(pattern)
        # The nonempty core is connected; unused vertices cannot connect its sites.
        active = [i for i, k in enumerate(kinds) if k != "-"]
        if not active or not nx.is_connected(host.subgraph(active)):
            continue
        yield from slot_decorations(host, kinds, limit)
