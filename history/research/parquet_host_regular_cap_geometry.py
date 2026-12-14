"""Construct exact convex geometry by trying a regular base for triangular caps.

When four or five equilateral triangular facets meet at a vertex, try a planar
regular polygon on the surrounding cycle. These are optional trial distances.
Only a complete set of coordinates checked on the original facets is accepted.
"""
from itertools import combinations

from parquet_host_distances import METHOD, REAL, exact_expression, pair, search_metric


def regular_cap_diagonals(facets, lengths):
    incidence = {}
    for ring, _ in facets:
        for v in ring:
            incidence.setdefault(v, []).append(ring)
    caps = []
    for v, faces in incidence.items():
        if len(faces) not in (4, 5) or any(len(f) != 3 for f in faces):
            continue
        rim = {pair(*[w for w in f if w != v]) for f in faces}
        vertices = sorted({w for e in rim for w in e})
        scale = lengths[next(iter(rim))]
        if len(vertices) != len(faces) or any(lengths[e] != scale for e in rim):
            continue
        ratio = REAL(2).sqrt() if len(faces) == 4 else (1+REAL(5).sqrt())/2
        diagonals = {e: scale*ratio for e in combinations(vertices, 2) if e not in rim}
        caps.append((v, diagonals))
    return caps


def realize_regular_caps(facets, lengths):
    caps = regular_cap_diagonals(facets, lengths)
    for size in range(len(caps), 0, -1):
        for group in combinations(caps, size):
            trial = dict(lengths)
            inconsistent = False
            for _, diagonals in group:
                for e, length in diagonals.items():
                    if e in trial and trial[e] != length:
                        inconsistent = True
                    trial[e] = length
            if inconsistent:
                continue
            points, _ = search_metric(facets, trial, set(trial))
            if points is not None:
                return dict(status="realized", method=METHOD, regular_cap_apices=[v for v, _ in group],
                            coordinate_format="flint-fexpr",
                            coordinates={str(v): [exact_expression(x) for x in p]
                                         for v, p in sorted(points.items())})
    return None


# A, B, C, D are the cap rim in cyclic order. The lowercase letters are the
# corresponding opposite rail ends. P is the common apex, Q is the simple
# vertex of the attached regular tetrahedron with neighbors B, C, P.
RAIL_CAP = (
    ("AabB", (120,120,60,60)), ("BbcC", (90,)*4),
    ("CcdD", (60,60,120,120)), ("DdaA", (90,)*4),
    ("ABP", (60,)*3), ("DAP", (60,)*3), ("CDP", (60,)*3),
    ("BQP", (60,)*3), ("BCQ", (60,)*3), ("CPQ", (60,)*3),
)
RAIL_METHOD = "parallel rectangular planes and tetrahedral cap"


def _flag_graph(facets):
    import networkx as nx
    graph = nx.Graph()
    for i,(ring,angles) in enumerate(facets):
        f = ('face',i)
        graph.add_node(f, kind=('face',tuple(sorted(angles))))
        for j,(v,angle) in enumerate(zip(ring,angles)):
            vertex = ('vertex',v)
            graph.add_node(vertex, kind=('vertex',))
            graph.add_edge(f,vertex, kind=angle)
            graph.add_edge(vertex,('vertex',ring[j-1]), kind='side')
    return graph


def reject_tetrahedral_rail_cap(facets):
    """Recognize the parallel-band obstruction in a convex polyhedral sphere.

    The four bridge rails have a common direction. Their two ends on each cap
    are consistently paired by the four convex side facets. The four side
    supporting planes project along the rails to four supporting lines; hence
    the projected rim ABCD is a strictly convex quadrilateral. The six
    edge-connected equilateral triangles give every cap edge length 1.
    Orthogonal projection preserves unit lengths on AD and BC (rectangles)
    and gives length sqrt(3)/2 on AB and CD (60/120 trapezoids). Opposite
    equal sides make the projected rim a parallelogram. Since AD and BC were
    already perpendicular to the rails, C-B=D-A also holds in space.

    Put u=B-A and X=P+u. Since A+u=B and D+u=C, the distances from X to
    P,B,C are |AB|,|PA|,|PD|, all 1. The signed height of X above plane
    PBC is the negative of A's height. At Q the three triangular facets
    form the simplicial tangent cone on the rays to P,B,C. Any other vertex
    on Q's side of the neighbors' plane would lie in the tetrahedron QPBC,
    contrary to extremality. Thus A is strictly opposite Q. Of the two
    tetrahedral completions only X lies there with Q, so X=Q. Translation
    by u sends rectangular supporting plane ADda to supporting plane BCcb.
    P is strictly between the two planes. Consequently P+u is strictly past
    BCcb, which contradicts convexity.
    """
    from networkx.algorithms.isomorphism import GraphMatcher
    if sum(len(r)==3 for r,_ in facets)<6 or sum(len(r)==4 for r,_ in facets)<4:
        return None
    def matching(a,b):
        return a['kind'] == b['kind']
    target = _flag_graph(facets)
    motif = _flag_graph(RAIL_CAP)
    matcher = GraphMatcher(target,motif,node_match=matching,edge_match=matching)
    for injection in matcher.subgraph_monomorphisms_iter():
        image = {v[1]:k[1] for k,v in injection.items() if v[0]=='vertex'}
        if sum(image['Q'] in r for r,_ in facets)==3:
            return dict(status="excluded",method=RAIL_METHOD,vertices=image)
    return None


def check_rail_exclusion(facets, result):
    """Directly check the injected facets, without using a subgraph finder."""
    if result.get('method') != RAIL_METHOD or result.get('status') != 'excluded':
        return False
    def key(ring, angles):
        labels = tuple(zip(ring,angles))
        return min(sequence[k:]+sequence[:k] for sequence in (labels,labels[::-1])
                   for k in range(len(labels)))
    image = result['vertices']
    if set(image)!=set("ABCDabcdPQ") or len(set(image.values()))!=10:
        return False
    target = {key(r,w) for r,w in facets}
    return (sum(image['Q'] in r for r,_ in facets)==3 and
            all(key([image[c] for c in r],w) in target for r,w in RAIL_CAP))
