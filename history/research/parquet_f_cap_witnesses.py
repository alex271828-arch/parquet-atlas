"""Construct 15 closed F-polyhedra and certify their labelled maps.

Run with Python 3.10 and python-flint 0.9. Coordinates are built twice:
in Q(zeta_120) for exact incident-plane / corner-angle identities, and with
outward-rounded Arb balls for the signs in the intended real embedding.
The F bases are regular pentagons of side 4 with triangular-lattice strips
on two separated sides. Polygon labels refer to maximal faces.
"""

from collections import deque
from hashlib import sha256
from itertools import combinations_with_replacement
import json

from flint import arb, ctx, fmpq, fmpz_poly
from flint.types._gr import gr_nf_fmpz_poly_ctx
from parquet_trivalent_survey import FACES, relabel
from parquet_trivalent_ring import dihedral_ball, stars, trig_ball


F = (5, 30, 6, 6, 30, 30, 6, 6, 30)
# (wall width, total decrease in each side length from wall to cap end)
CAPS = {
    "none": (2, 0),
    "frustum": (2, 1),
    "apex": (2, 2),
    "vertical_ridge": (1, 1),
    "horizontal_ridge": (3, 2),
}


def add(u, v):
    return tuple(a + b for a, b in zip(u, v))


def sub(u, v):
    return tuple(a - b for a, b in zip(u, v))


def scale(u, r):
    return tuple(a * r for a in u)


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def cross(u, v):
    return (u[1]*v[2] - u[2]*v[1], u[2]*v[0] - u[0]*v[2], u[0]*v[1] - u[1]*v[0])


def left(d):
    return (-d[1], d[0])


def trig_tables():
    """Cosines/sines of 2*pi*j/120 in parallel exact and ball embeddings."""
    K = gr_nf_fmpz_poly_ctx.new(fmpz_poly.cyclotomic(120))
    z = K.gen()
    powers = [z**j for j in range(120)]
    exact = [((powers[j] + powers[-j])/2,
              (powers[j] - powers[-j])/(2*powers[30])) for j in range(120)]
    balls = [(arb.cos_pi_fmpq(fmpq(j,60)), arb.sin_pi_fmpq(fmpq(j,60)))
             for j in range(120)]
    return exact, balls


def model(cap_pair, trig):
    """Build a marked oriented incidence complex and its coordinates."""
    one, zero = trig[0]
    width = {k: CAPS[c][0] for k, c in zip((1, 3), cap_pair)}
    p = (zero, zero)
    base = []
    for k in range(5):
        d = trig[(-24*k) % 120]
        base.append(p)
        if k in width:
            rows = 4-width[k]
            # r unit-lattice rows outside this pentagon edge: bases 4 and 4-r.
            a = add(add(p, scale(d, (rows*one)/2)), scale(left(d), rows*trig[20][1]))
            base.extend((a, add(a, scale(d, width[k]))))
        p = add(p, scale(d, 4))
    caps = {i: CAPS[c] for i, c in zip((2, 6), cap_pair) if c != "none"}
    return capped_prism(base, F, 2, caps, trig)


def capped_prism(base, word, height, caps, trig):
    """Cap selected walls of a clockwise prism with integer wall widths.

    Each cap specifies its wall width and the total decrease in both
    dimensions at its end. Coordinates use the supplied trig embedding.
    """
    one, zero = trig[0]
    size = len(base)
    vertices = [(*q, z) for z in (zero, height*one) for q in base]
    # Store face cycles in arbitrary orientation until orient_faces().
    faces = [(list(range(size)), word), (list(range(size, 2*size)), word)]
    for i in range(size):
        j = (i+1) % size
        wall = [i, j, j+size, i+size]
        if i not in caps:
            faces.append((wall, (4,)*4))
            continue
        s, g = caps[i]
        d = scale(sub(base[j], base[i]), one/s)
        outward = left(d)
        # The offset g/2 at each end equals the cap depth divided by sqrt(2).
        shift = scale(outward, g*trig[15][0])
        cap_points = {}
        inset = []
        for x2, z2 in ((g,g), (2*s-g,g), (2*s-g,2*height-g), (g,2*height-g)):
            key = (x2, z2)
            if key not in cap_points:
                cap_points[key] = len(vertices)
                xy = add(add(base[i], scale(d, (x2*one)/2)), shift)
                vertices.append((*xy, (z2*one)/2))
            inset.append(cap_points[key])
        for a in range(4):
            b = (a+1) % 4
            panel = [wall[a], wall[b], inset[b]]
            if inset[a] == inset[b]:
                faces.append((panel, (3,3,3)))
            else:
                faces.append((panel + [inset[a]], (3,3,6,6)))
        if len(cap_points) == 4:
            faces.append((inset, (4,)*4))
    return vertices, faces


def verify_geometry(exact, balls, trig):
    vertices, faces = exact
    approx, check_faces = balls
    assert faces == check_faces
    for ring, labels in faces:
        a, b, c = [vertices[i] for i in ring[:3]]
        normal = cross(sub(b, a), sub(c, a))
        assert all(dot(normal, sub(vertices[i], a)) == 0 for i in ring)
        a, b, c = [approx[i] for i in ring[:3]]
        normal = cross(sub(b, a), sub(c, a))
        heights = [dot(normal, sub(p, a)) for j, p in enumerate(approx) if j not in ring]
        assert all(s > 0 for s in heights) or all(s < 0 for s in heights)
        # Verify the listed cyclic order, along with strict extremality of
        # every vertex of this supported polygon.
        for j, k in zip(ring, ring[1:] + ring[:1]):
            ray = sub(approx[k], approx[j])
            assert all(dot(normal, cross(ray, sub(approx[i], approx[j]))) > 0
                       for i in ring if i not in (j, k))
        for j, n in enumerate(labels):
            indices = (ring[j-1], ring[j], ring[(j+1) % len(ring)])
            a, b, c = [vertices[i] for i in indices]
            u, v = sub(a, b), sub(c, b)
            cosine = -trig[120//n][0]
            assert dot(u,v)**2 == dot(u,u)*dot(v,v)*cosine**2
            if n != 4:
                a, b, c = [approx[i] for i in indices]
                sign = dot(sub(a,b), sub(c,b))
                assert sign > 0 if n == 3 else sign < 0


def oriented_faces(faces):
    # Check that every undirected edge belongs to two faces, then transport
    # consistent orientations from face 0 across the whole surface.
    uses = {}
    for i, (ring, _) in enumerate(faces):
        for a, b in zip(ring, ring[1:]+ring[:1]):
            uses.setdefault(tuple(sorted((a,b))), []).append((i, a < b))
    adjacent = [[] for _ in faces]
    for pair in uses.values():
        (a, forward), (b, other_forward) = pair
        adjacent[a].append((b, forward == other_forward))
        adjacent[b].append((a, forward == other_forward))
    reversed_face = {0:False}
    work = [0]
    while work:
        i = work.pop()
        for j, across in adjacent[i]:
            reversal = reversed_face[i] ^ across
            if j in reversed_face:
                assert reversed_face[j] == reversal
            else:
                reversed_face[j] = reversal
                work.append(j)
    assert len(reversed_face) == len(faces)
    return [(ring[::-1], lbl[::-1]) if reversed_face[i] else (ring, lbl)
            for i,(ring,lbl) in enumerate(faces)]


def canonical_map(faces):
    # No face or vertex labels from the construction are distinguished.
    # Choose every directed root and both orientations, traversing by the
    # two permutations: next edge of the face and opposite at the edge.
    faces = oriented_faces(faces)
    best = None
    for reflection in (False, True):
        next_edge, labels = {}, {}
        for ring, word in faces:
            if reflection:
                ring, word = ring[::-1], word[::-1]
            for i, a in enumerate(ring):
                edge = (a, ring[(i+1) % len(ring)])
                assert edge not in labels
                labels[edge] = word[i]
                next_edge[edge] = (edge[1], ring[(i+2) % len(ring)])
        for root in labels:
            numbers = {root:0}
            queue = deque([root])
            code = []
            while queue:
                edge = queue.popleft()
                line = [labels[edge]]
                for successor in (next_edge[edge], edge[::-1]):
                    if successor not in numbers:
                        numbers[successor] = len(numbers)
                        queue.append(successor)
                    line.append(numbers[successor])
                code.append(tuple(line))
            assert len(code) == len(labels)
            if best is None or code < best:
                best = code
    return tuple(best)


def verify():
    ctx.prec = 192
    check_layer_data()
    exact_trig, ball_trig = trig_tables()
    rows = []
    canonical = set()
    for pair in combinations_with_replacement(CAPS, 2):
        exact = model(pair, exact_trig)
        balls = model(pair, ball_trig)
        verify_geometry(exact, balls, exact_trig)
        vertices, faces = exact
        code = canonical_map(faces)
        assert code not in canonical
        canonical.add(code)
        edges = sum(len(ring) for ring, _ in faces)//2
        assert len(vertices) - edges + len(faces) == 2
        rows.append({
            "cap_kinds":pair, "base_edge_indices":[2, 6],
            "number_of_degree_four_corners_on_mark":2 * sum(kind != "none" for kind in pair),
            "cap_wall_widths":[CAPS[c][0] for c in pair],
            "decrease_in_cap_width":[CAPS[c][1] for c in pair],
            "V":len(vertices), "E":edges, "F":len(faces),
            "unmarked_canonical_map_sha256":sha256(repr(code).encode()).hexdigest(),
            "one_layer_neighbor_facet_indices":[
                i for i, (ring, _) in enumerate(faces)
                if i != 0 and any(v < 9 for v in ring)
            ],
            "facets":[{"vertices":v, "corner_labels":w} for v,w in faces],
        })
    return {"pentagon_side":4, "prism_height":2, "marked_facet_index":0,
            "marked_base_vertices":list(range(9)), "upper_copy_vertices":list(range(9,18)),
            "angle_convention":"Each face word labels corners in the same order as its vertex cycle.",
            "one_layer_convention":"Facet 0 together with the listed neighbor facets, "
                                  "using the shared vertex indices of this witness.",
            "parquet_witnesses":"The bases use a regular side-4 pentagon and two trapezoidal "
                                "strips of unit equilateral triangles. All other maximal faces "
                                "are rectangles of integer side lengths, equilateral triangles, "
                                "or 60/120 trapezoids of integer triangular-lattice dimensions.",
            "distinct_unmarked_types":len(canonical),
            "witnesses":rows}


def check_layer_data():
    def rooted_words(prefix):
        words = FACES + ((3, 3, 3), (4, 4, 4, 4))
        return {w for face in words for k in range(len(face)) for d in (1, -1)
                if (w := relabel(face, k, d))[:len(prefix)] == prefix}

    assert rooted_words((4, 4)) == {(4, 4, 4, 4), (4, 4, 12, 3, 12), (4, 4, 12, 6, 6, 12)}
    assert rooted_words((3, 3)) == {(3, 3, 3), (3, 3, 6, 6)}
    assert [w for w in FACES if 5 in w and len(w) >= 9] == [(6, 6, 30, 5, 30, 6, 6, 30, 30)]
    for f in set(F):
        gap_cos = trig_ball(f)[0] / 2
        assert all(not gap_cos.overlaps(trig_ball(n)[0]) for n in (3, 4, 5))
    # A putative external corner label n>60 at a 6--6 site predicts a
    # dihedral on the adjacent 6--30 edge larger than the 30 allows.
    limit_cos = (4 * trig_ball(60)[0] + 1) / 3
    assert all(dihedral_ball(30, near, far) > limit_cos for near, far in stars(30))
    assert -(arb.pi()/30).tan()/arb(3).sqrt() > limit_cos


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
