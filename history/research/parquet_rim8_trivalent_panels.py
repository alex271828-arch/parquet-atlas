"""Construct the trivalent-rim closures by clipping a cube at its corners and edges."""
from collections import defaultdict
from itertools import combinations, permutations, product

from parquet_layer_links import cross, dot
from parquet_mixed_chains import REAL


def support_orbit(deep, selected):
    """Canonical pair of coordinate panels and cube edges under all cube symmetries."""
    images = []
    for order in permutations(range(3)):
        for signs in product((-1, 1), repeat=3):
            def transform(normals):
                return tuple(sorted(tuple(signs[i]*n[j] for i, j in enumerate(order))
                                    for n in normals))
            images.append((transform(deep), transform(selected)))
    return min(images)


def collapsed_panel_orbits():
    """Independently enumerate support choices with at least one collapsed octagon.

    Fix one, two, or three mutually adjacent positive coordinate panels.
    Every bordering cube edge is beveled. A marked B requires a cube corner
    outside these panels with exactly two incident selected edges.
    """
    corners = tuple(product((-1, 1), repeat=3))
    edges = {q for q in product((-1, 0, 1), repeat=3) if q.count(0) == 1}
    positive_axes = ((1,0,0), (0,1,0), (0,0,1))
    records, keys = [], set()
    for k in (1, 2, 3):
        deep = positive_axes[:k]
        required = {q for q in edges if any(dot(q, d) == 1 for d in deep)}
        free = sorted(edges - required)
        available = [v for v in corners if all(dot(v, d) != 1 for d in deep)]
        orbit_keys, count = set(), 0
        for bits in product((False, True), repeat=len(free)):
            selected = required | {q for q, use in zip(free,bits) if use}
            if any(sum(dot(v, q) == 2 for q in selected) == 2 for v in available):
                count += 1
                orbit_keys.add(support_orbit(deep, selected))
        records.append({"collapsed_coordinate_panels": k,
                        "eligible_edge_sets_with_panels_fixed": count,
                        "symmetry_orbits": len(orbit_keys)})
        keys.update(orbit_keys)
    assert [row["eligible_edge_sets_with_panels_fixed"] for row in records] == [209,19,3]
    assert [row["symmetry_orbits"] for row in records] == [37,7,1]
    return records, keys


def cube_normal(normal):
    """Primitive integer representative of an observed outward normal."""
    scale = next(abs(x) for x in normal if x != 0)
    signed = tuple(1 if REAL.gt(x, 0) else -1 if REAL.lt(x, 0) else 0 for x in normal)
    assert all(x == scale*s for x, s in zip(normal, signed))
    return signed


def panel_clipping(facets):
    """Verify the cube construction for every trivalent B marking.

    A shortened panel is a former octagon with four zero diagonal edges.
    Its four surviving sides bound a rectangle. Ordinary edge bevels can
    be chosen shallow enough to prescribe the marked triangle independently.
    """
    rings = [r for r, _, _, _ in facets]
    normals = [cube_normal(n) for _, _, n, _ in facets]
    axes = [(1,0,0), (0,1,0), (0,0,1), (-1,0,0), (0,-1,0), (0,0,-1)]
    signs = list(product((-1, 1), repeat=3))
    assert len(set(normals)) == len(normals) and set(axes + signs) <= set(normals)
    deep = {n for n, ring in zip(normals, rings) if n in axes and len(ring) == 4}
    for n, ring in zip(normals, rings):
        if n in axes:
            assert len(ring) == (4 if n in deep else 8)
    assert all(sum(n[j] != 0 for n in deep) <= 1 for j in range(3))
    # The cube has half-side 100. In corner deficits X,Y,Z the vertex
    # cut is X+Y+Z >= t; selecting edge XY imposes X+Y >= b.
    cuts, selected = {}, []
    for n, ring in zip(normals, rings):
        if n in axes:
            continue
        count = sum(dot(n, p) == 1 for p in deep)
        if n in signs:
            cuts[n] = 8 if count == 0 else 4*(count+1)
        else:
            assert sum(s != 0 for s in n) == 2 and len(ring) == 4
            cuts[n] = 1 if count == 0 else 4*count
            selected.append(n)
    fans = defaultdict(list)
    for j, ring in enumerate(rings):
        for v in ring:
            fans[v].append(j)
    triples = {}
    for v, fan in fans.items():
        for i, j, k in combinations(fan, 3):
            a, b, c = (normals[h] for h in (i, j, k))
            A, B, C = cross(b, c), cross(c, a), cross(a, b)
            det = dot(a, A)
            if det:
                triples[v] = (i, j, k, A, B, C, det)
                break
        assert v in triples

    def certify(depths, *, strict, half_side=100, save_points=False):
        # Cramer's rule uses integers for every incidence and strict slack.
        h = [half_side*sum(abs(s) for s in n) - depths.get(n, 0) for n in normals]
        points = {}
        for v, (i, j, k, A, B, C, det) in triples.items():
            p = tuple(h[i]*a + h[j]*b + h[k]*c for a, b, c in zip(A, B, C))
            for face, n in enumerate(normals):
                slack = (h[face]*det - dot(n, p))*det
                if face in fans[v]:
                    assert slack == 0
                elif strict:
                    assert slack > 0
                else:
                    assert slack >= 0
            if save_points:
                assert all(x % det == 0 for x in p)
                points[v] = tuple(x//det for x in p)
        return points

    points = certify(cuts, strict=True, save_points=True)
    for ring, _, _, directions in facets:
        for a, b, d in zip(ring, ring[1:] + ring[:1], directions):
            step = tuple(REAL(y-x) for x, y in zip(points[a], points[b]))
            assert cross(step, d) == (0, 0, 0) and REAL.gt(dot(step, d), 0)

    markings = []
    for n in signs:
        if any(dot(n, d) == 1 for d in deep):
            continue
        incident = [q for q in selected if dot(q, n) == 2]
        if len(incident) != 2:
            continue
        markings.append(n)
        # With t=1, prescribe the two fractions u,v on the two selected
        # edges. At the three limit metrics the same oriented faces may
        # degenerate, but all halfspace inequalities still hold.
        changed = dict(cuts)
        changed[n] = 1
        for u, v in ((0, 0), (1, 0), (0, 1)):
            changed[incident[0]], changed[incident[1]] = u, v
            certify(changed, strict=False)
        # At the barycenter (u,v)=(1/3,1/3) check strict supports using
        # integers in the cube scaled by 3.
        scaled = {q: 3*b for q, b in changed.items()}
        scaled[incident[0]] = scaled[incident[1]] = 1
        certify(scaled, strict=True, half_side=300)
    assert markings
    return {"rectangular_coordinate_panels": sorted(deep),
            "edge_bevel_normals": sorted(selected), "marked_cube_corners_checked": markings}
