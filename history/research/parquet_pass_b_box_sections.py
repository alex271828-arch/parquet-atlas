"""Enumerate three-dimensional diagonal sections of four-boxes with a B facet."""
from collections import defaultdict
from functools import reduce
from itertools import combinations, combinations_with_replacement, product
from math import gcd
import gzip
import json

from flint import fmpz_mat

from parquet_pass_b_vertex_parents import OUT
from parquet_rim10_search_topology import map_code
from parquet_sixty_trivalent_sweep import fingerprint


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def section(lengths, level):
    """Use the box edges for vertices and the two-coordinate sections for edges."""
    vertices = set()
    for j in range(4):
        bounds = [(0,) if i == j else (0, a) for i, a in enumerate(lengths)]
        for fixed in product(*bounds):
            value = level - sum(fixed)
            if 0 <= value <= lengths[j]:
                vertices.add(fixed[:j] + (value,) + fixed[j+1:])
    points = sorted(vertices)
    faces = []
    for i, length in enumerate(lengths):
        for side in (0, length):
            indices = [v for v, p in enumerate(points) if p[i] == side]
            if len(indices) < 3:
                continue
            adjacent = defaultdict(list)
            for j in range(4):
                if i == j:
                    continue
                for bound in (0, lengths[j]):
                    edge = [v for v in indices if points[v][j] == bound]
                    if len(edge) == 2:
                        u, v = edge
                        adjacent[u].append(v)
                        adjacent[v].append(u)
            assert all(len(adjacent[v]) == 2 for v in indices)
            ring = [indices[0]]
            while len(ring) < len(indices):
                ring.append(next(v for v in adjacent[ring[-1]] if v not in ring))
            assert ring[0] in adjacent[ring[-1]]
            word = []
            for k, v in enumerate(ring):
                left = points[ring[k-1]]
                here = points[v]
                right = points[ring[(k+1) % len(ring)]]
                a = tuple(x-y for x, y in zip(left, here))
                b = tuple(x-y for x, y in zip(right, here))
                cosine_numerator = dot(a, b)
                assert 4*cosine_numerator**2 == dot(a, a)*dot(b, b)
                word.append(3 if cosine_numerator > 0 else 6)
            faces.append((ring, word))
    if any(len(ring) == 5 for ring, word in faces):
        return map_code(faces, None)
    return None


def representatives():
    """Find a rational interior point of each subset-sum sign pattern, including ties."""
    # Order the sides and identify complementary slices by central inversion.
    domain = ((1, 0, 0, 0, 0), (-1, 1, 0, 0, 0), (0, -1, 1, 0, 0),
              (0, 0, -1, 1, 0), (0, 0, 0, 0, 1), (1, 1, 1, 1, -2))
    cuts = [(*bits, -1) for bits in product((0, 1), repeat=4)]
    planes = list(dict.fromkeys(domain + tuple(cuts)))
    rays = set()
    for rows in combinations(planes, 4):
        # The signed maximal minors span the kernel of four independent rows.
        ray = tuple((-1)**i * int(fmpz_mat([r[:i] + r[i+1:] for r in rows]).det())
                    for i in range(5))
        divisor = reduce(gcd, ray)
        if divisor == 0:
            continue
        if sum(ray[:4]) < 0:
            divisor = -divisor
        ray = tuple(x//divisor for x in ray)
        if all(dot(h, ray) >= 0 for h in domain):
            rays.add(ray)
    # Every closed cone of the arrangement is pointed. Its extreme rays
    # occur in the list above, including along the walls of the initial domain.
    cells = {frozenset(rays)}
    for h in cuts:
        positive = {r for r in rays if dot(h, r) >= 0}
        negative = {r for r in rays if dot(h, r) <= 0}
        cells = {cell & half for cell in cells
                 for half in (positive, negative, positive & negative) if cell & half}
    samples = {}
    for cell in cells:
        p = tuple(map(sum, zip(*cell)))
        if p[0] > 0 and p[4] > 0:
            signs = tuple((dot(h, p) > 0) - (dot(h, p) < 0) for h in cuts)
            samples[signs] = p
    return samples


def run():
    maps = {}
    samples = representatives()
    for p in samples.values():
        code = section(p[:4], p[4])
        if code is not None:
            maps[fingerprint(code)] = code
    atlas = json.loads((OUT/'contact-atlas.json').read_bytes())
    empty, = (row['cores'] for row in atlas['classes'] if row['sites'] == 0)
    with gzip.open(OUT/'residual-core-codes.json.gz', 'rt') as src:
        codes = json.load(src)
    expected = {k: tuple(map(tuple, codes[k])) for k in empty
                if {d[0] for d in codes[k]} == {3, 6}}
    assert maps == expected
    # Give small, directly usable integer parameters for every output.
    witnesses = {}
    for a in combinations_with_replacement((2, 4, 6, 8, 10), 4):
        for level in range(1, sum(a)//2+1):
            code = section(a, level)
            if code is not None:
                witnesses.setdefault(fingerprint(code), (a, level))
    assert witnesses.keys() == maps.keys()
    return dict(subset_sum_patterns=len(samples), empty_cores=len(empty),
                distinct_box_section_cores=len(maps), witnesses=witnesses)


if __name__ == '__main__':
    print(json.dumps(run(), indent=2))
