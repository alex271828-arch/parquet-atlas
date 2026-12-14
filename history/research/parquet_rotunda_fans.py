"""Verify one algebraic normal fan for each paired-rotunda join and its restorations.

Run with python3.10 research/parquet_rotunda_fans.py. No census input is needed.
Each old vertex gives a strictly convex spherical cell. All cells have consistent
orientation, and the turns about each facet ray sum to one revolution. Hence the
spherical map is a covering of the sphere and has degree one. The optional
nonpentagon diagonals subdivide these cells with the required endpoint angles.

Positive edge lengths satisfying planar face closure therefore suffice. The
edge vectors integrate on the sphere to vertex positions. These positions are
the gradients of a continuous piecewise-linear function on the fan. The bends
across its walls are the prescribed positive edge lengths, so this is a convex
support function with exactly the prescribed facets and edges.
"""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product

from parquet_f_cap_witnesses import add, cross, dot, oriented_faces, scale, sub
from parquet_mixed_chains import COMPLEX, REAL, trig
from parquet_pass_b_birotunda_cores import decorated_seam, seam_orbit, whole_belt
from parquet_pass_b_vertex_parents import CoreTopology, candidates, raw_map
from parquet_rotunda_burnside import contacts, group
from parquet_sixty_q27_contract_maps import canonical, contract
from parquet_sixty_q27_independent_core_openings import vertex_actions


PHI = (1 + REAL(5).sqrt()) / 2
ROOT40 = COMPLEX(-1) ** (COMPLEX(1) / 20)
POLE = (REAL(0), REAL(0), REAL(1))


def polar(step, height, radius=1):
    """An axial vector at azimuth step*pi/20."""
    direction = ROOT40 ** (step % 40)
    return (radius * REAL(direction.real), radius * REAL(direction.imag), REAL(height))


def cap_normals(offset, sign):
    """Six vertex rays and ten triangular-face rays of a regular icosahedron."""
    height = 1 / REAL(5).sqrt()
    upper = [polar(offset + 8*i, height, 2*height) for i in range(5)]
    lower = [polar(offset + 8*i + 4, -height, 2*height) for i in range(5)]
    cap, seam = [POLE], []
    for i, p in enumerate(upper):
        q = upper[(i+1) % 5]
        cap.extend((add(POLE, add(p, q)), p, add(add(p, q), lower[i])))
        seam.append(add(p, add(lower[i-1], lower[i])))
    return [[(x, y, sign*z) for x, y, z in rays] for rays in (cap, seam)]


def antiprism_normals():
    # Circumradius one. Offset the lower decagon by half an edge and choose
    # its height to make the triangular walls equilateral.
    upper = [polar(4*i-2, 0) for i in range(10)]
    base = sub(upper[1], upper[0])
    offset = sub(polar(0, 0), upper[0])
    height = (dot(base, base) - dot(offset, offset)).sqrt()
    lower = [polar(4*i, -height) for i in range(10)]
    center = scale(POLE, -height/2)
    walls = []
    for i in range(10):
        j = (i+1) % 10
        for a, b, c in ((upper[i], upper[j], lower[i]), (upper[j], lower[i], lower[j])):
            normal = cross(sub(b, a), sub(c, a))
            walls.append(scale(normal, REAL.cmp(dot(normal, sub(a, center)), 0)))
    return walls


def joins():
    upper, towards_upper = cap_normals(0, 1)
    lower, towards_lower = cap_normals(0, -1)
    for word in product(range(3), repeat=5):
        if word == seam_orbit(word):
            seam = [(towards_upper if s == 1 else towards_lower)[i]
                    for i, s in enumerate(word) if s]
            shifts = {20+5*(s-1)+i for i,s in enumerate(word) if s}
            yield 'seam', shifts, decorated_seam(word), upper + lower + seam

    slope = REAL((ROOT40**2).imag) / PHI  # sin(pi/10)/phi
    for kind, shift in (('rectangles', 0), ('rectangles', 1), ('trapezoids', 1), ('antiprism', 0)):
        if kind == 'antiprism':
            lower, _ = cap_normals(2, -1)
            belt = antiprism_normals()
        else:
            lower, _ = cap_normals(4*shift, -1)
            belt = [polar(4*i, (-1)**i * slope if kind == 'trapezoids' else 0) for i in range(10)]
        name = kind if kind == 'antiprism' else kind+str(shift)
        yield name, set(), whole_belt(kind, shift), upper + lower + belt


def restored_faces(core, selected):
    """Retain original facet indices for their normals during simultaneous restoration."""
    covered = Counter(core.vid[d] for i in selected for d in core.faces[i])
    degrees = {s[0]: len(s) for s in core.stars}
    faces, original = [], []
    for i, face in enumerate(core.faces):
        if i in selected:
            continue
        ring, word = [], []
        for d in face:
            v = core.vid[d]
            across = core.fid[core.twin[d]]
            if not covered[v] or (covered[v] == 1 and degrees[v] == 4):
                # A retained pentagon across a contact keeps its old corner.
                touches = across in selected or core.fid[core.twin[core.prev[d]]] in selected
                ring.append(v)
                word.append(6 if covered[v] and touches else core.label[d])
            if across in selected:
                ring.append(-1-across)
                word.append(3)
        faces.append((ring, word))
        original.append(i)
    return raw_map(faces)[0], original


def panel(i):
    """Index a pentagon by its cap and location in the corresponding wheel."""
    b, j = divmod(i, 16)
    if j == 0:
        return 30+b
    assert 2 <= j <= 14 and j % 3 == 2
    return 20+5*b+j//3


def check_action(core, original, kind, shifts, R):
    # Reconstruct surviving sites from the two incident pentagons.
    site = {}
    for v, pair in core.optional.items():
        u, w = sorted(panel(original[i]) for _,i in pair)
        b, i = divmod(u-20, 5)
        if w == 30+b:
            site[v] = 10*b+i
        else:
            assert w-u in (1, 4) and (w-20)//5 == b
            site[v] = 10*b+5+(i if w-u == 1 else 4)
    assert sorted(site.values()) == sorted(contacts(R))
    actual = Counter(tuple(site[p[v]] for v in site) for p in vertex_actions(core))
    expected = Counter(tuple(g[i] for i in site.values()) for g in group(kind)
                       if {g[i] for i in R} == R and {g[i] for i in shifts} == shifts)
    assert actual == expected


def check_join(kind, shifts, faces, normals):
    prototype = CoreTopology(raw_map(oriented_faces(faces))[0])
    eligible = candidates(prototype, {5})
    assert {panel(i) for i in eligible} == shifts | {30, 31}

    @cache
    def orientation(i, j, k):
        return REAL.cmp(dot(cross(normals[i], normals[j]), normals[k]), 0)

    @cache
    def correct_turn(i, j, k, label):
        # On facet i the two edge directions are n_i x n_j and n_i x n_k.
        a, b = cross(normals[i], normals[j]), cross(normals[i], normals[k])
        return dot(a, b) == -trig(label, True)[0] * (dot(a, a) * dot(b, b)).sqrt()

    @cache
    def cell_orientation(cycle):
        signs = {orientation(i, j, k) for i, j in zip(cycle, cycle[1:] + cycle[:1])
                 for k in cycle if k not in (i, j)}
        assert len(signs) == 1 and 0 not in signs, ('nonconvex cell', cycle)
        return signs.pop()

    marked = 0
    cores = set()
    for size in range(len(eligible)+1):
        for subset in combinations(eligible, size):
            raw, original = restored_faces(prototype, set(subset))
            core = CoreTopology(raw)
            for i, face in enumerate(core.faces):
                neighbors = [original[core.fid[core.twin[d]]] for d in face]
                for j, d in enumerate(face):
                    assert correct_turn(original[i], neighbors[j-1], neighbors[j], core.label[d])
                assert sum(Fraction(1, core.label[d]) for d in face) == 1

            orientations = set()
            for star in core.stars:
                cycle = tuple(original[core.fid[d]] for d in star)
                orientations.add(cell_orientation(cycle))
                if star[0] in core.optional:
                    # Insert the diagonal between the two nonpentagons a and c.
                    # Its two new corners on each are both 120-degree sectors.
                    for j, d in enumerate(star):
                        if core.label[d] == 3:
                            a, b, c, e = cycle[j:] + cycle[:j]
                            assert correct_turn(a, b, c, 6) and correct_turn(a, c, e, 6)
            assert len(orientations) == 1
            marked += 1
            code = canonical(*zip(*raw))
            if code not in cores:
                assert contract(code) == (code, 0)
                check_action(core, original, kind, shifts, {panel(i) for i in subset})
                cores.add(code)
    return marked, cores


def verify():
    counts = Counter()
    cores = set()
    for kind, shifts, faces, normals in joins():
        marked, new = check_join(kind, shifts, faces, normals)
        assert cores.isdisjoint(new)
        cores.update(new)
        counts['seam' if kind == 'seam' else 'belt'] += marked
        counts['joins'] += 1
    assert (counts['joins'], counts['seam'], counts['belt'], len(cores)) == (26, 1164, 16, 779)
    print(f"Verified {counts['joins']} joins, {counts['seam'] + counts['belt']} restoration subsets, "
          f"and {len(cores)} distinct cores. All fan, angle and symmetry checks passed.")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    verify()
