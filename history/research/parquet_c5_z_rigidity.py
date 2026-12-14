"""Compute the intrinsic edge-length dimension of pass-five maps containing Z.

Within a fixed angular map, write the planar edge-closure equations for each
face, identifying lengths on shared edges. Their real nullity is the dimension
of intrinsic metrics before taking the quotient by scale: strict positivity
is an open condition, and the archived realizations supply positive solutions.
"""
import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

from flint import fmpz_mat

OUTPUT = Path(__file__).resolve().parents[1] / "output"
EXAMPLE = "a1e359bae26de88cdf05f812642fefbe3a014d6a1d41d155688ac09a130d4d70"


def is_z(word):
    pairs = zip(word, word[1:] + word[:1])
    return 3 in word and 6 in word and any(a == b for a, b in pairs)


def long_base(word):
    """The long base connects the two acute corners in the word of Z."""
    return next(i for i, a in enumerate(word) if a == word[(i + 1) % 4] == 3)


def edge_cycles(faces):
    edges = {}
    cycles = []
    for vertices, word in faces:
        cycle = []
        for a, b in zip(vertices, vertices[1:] + vertices[:1]):
            edge = tuple(sorted((a, b)))
            cycle.append(edges.setdefault(edge, len(edges)))
        cycles.append((cycle, word))
    return edges, cycles


def length_classes(cycles, n):
    parent = list(range(n))

    def root(i):
        while i != parent[i]:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def join(a, b):
        parent[root(a)] = root(b)

    for edges, word in cycles:
        if len(word) == 3:
            join(edges[0], edges[1])
            join(edges[1], edges[2])
        elif is_z(word):
            i = long_base(word)
            join(edges[(i + 1) % 4], edges[i - 1])
        elif len(word) == 4:
            join(edges[0], edges[2])
            join(edges[1], edges[3])
    indices = {}
    return [indices.setdefault(root(i), len(indices)) for i in range(n)]


def trapezoid_zones(cycles):
    """Opposite-edge cycles through Z. Return the number of Z's in each cycle."""
    neighbors = defaultdict(list)
    bases = set()
    for edges, word in cycles:
        if len(word) != 4:
            continue
        if is_z(word):
            i = long_base(word)
            pairs = [(edges[i], edges[(i + 2) % 4])]
            bases.add(frozenset(pairs[0]))
        else:
            pairs = [(edges[0], edges[2]), (edges[1], edges[3])]
        for a, b in pairs:
            neighbors[a].append(b)
            neighbors[b].append(a)
    visited = set()
    sizes = []
    for edge in neighbors:
        if edge in visited:
            continue
        pending = [edge]
        component = set()
        links = set()
        while pending:
            a = pending.pop()
            if a in component:
                continue
            component.add(a)
            for b in neighbors[a]:
                links.add(frozenset((a, b)))
                pending.append(b)
        visited.update(component)
        if bases & links and all(len(neighbors[e]) == 2 for e in component):
            sizes.append(len(bases & links))
    return sorted(sizes)


def rational_matrix(rows, n):
    """Restrict scalars from Q(t) to Q, where t*t = 1 - t."""
    matrix = []
    for row in rows:
        real = [0] * (2 * n)
        irr = [0] * (2 * n)
        for j, a, b in row:
            # Multiplication of u+v*t by a+b*t.
            real[2 * j] += a
            real[2 * j + 1] += b
            irr[2 * j] += b
            irr[2 * j + 1] += a - b
        matrix.extend((real, irr))
    return fmpz_mat(matrix) if matrix else fmpz_mat(0, 2 * n)


# z^j = X[j] + Y[j]*z, z a primitive fifth root, t=z+1/z.
# Each coefficient is expressed as a pair (a,b) representing a+b*t.
PENT_X = ((1, 0), (0, 0), (-1, 0), (0, -1), (0, 1))
PENT_Y = ((0, 0), (1, 0), (0, 1), (0, -1), (-1, 0))


def equations(cycles, indices):
    rows = []
    trapezoids = []
    for edges, word in cycles:
        cycle = [indices[i] for i in edges]
        if is_z(word):
            i = long_base(word)
            long, short, leg = cycle[i], cycle[(i + 2) % 4], cycle[(i + 1) % 4]
            rows.append([(long, 1, 0), (short, -1, 0), (leg, -1, 0)])
            trapezoids.append((long, short, leg))
        elif len(word) == 5:
            for coefficients in (PENT_X, PENT_Y):
                rows.append([(k, a, b) for k, (a, b) in zip(cycle, coefficients)])
    return rows, trapezoids


def analyse(faces, full=False):
    edges, cycles = edge_cycles(faces)
    indices = length_classes(cycles, len(edges))
    n = len(set(indices))
    rows, trapezoids = equations(cycles, indices)
    rank = rational_matrix(rows, n).rank()
    assert rank % 2 == 0 and rank < 2 * n
    dimension = n - rank // 2
    if not full:
        return dimension
    groups = defaultdict(list)
    for edge, i in edges.items():
        groups[indices[i]].append(edge)
    return dict(nullity=dimension, edge_classes=dict(groups),
                trapezoids_long_short_leg=trapezoids,
                rank_over_Q_after_restriction_of_scalars=rank,
                vertices=len({v for e in edges for v in e}), edges=len(edges),
                facets=len(faces), faces=faces)


def main():
    census = Counter()
    rigid = []
    example = None
    zone_counts = Counter()
    zone_sizes = Counter()
    zone_records = {}
    source = "parquet-pass-5-maps.jsonl.gz"
    with gzip.open(OUTPUT / source, "rt") as stream:
        for item in map(json.loads, stream):
            faces = item["faces"]
            if not any(is_z(word) for _, word in faces):
                continue
            sizes = trapezoid_zones(edge_cycles(faces)[1])
            zone_counts[len(sizes)] += 1
            zone_sizes.update(sizes)
            if sizes:
                zone_records[item["id"]] = sizes
            dimension = analyse(faces)
            census[dimension] += 1
            if dimension == 1:
                rigid.append((len(faces), item["id"]))
            if item["id"] == EXAMPLE:
                example = analyse(faces, full=True)
                assert sorted(map(len, example["edge_classes"].values())) == [1, 2, 23]
    assert min(rigid)[0] == example["facets"] and example["nullity"] == 1
    result = dict(source=source, maps=sum(census.values()),
                  intrinsic_dimension=dict(sorted(census.items())),
                  rigid_maps=sorted(rigid), example_id=EXAMPLE, example=example,
                  maps_by_number_of_Z_zones=dict(sorted(zone_counts.items())),
                  zones_by_number_of_Z_faces=dict(sorted(zone_sizes.items())),
                  maps_with_Z_zones=zone_records)
    with (OUTPUT / "parquet-c5-z-rigidity.json").open("w") as stream:
        json.dump(result, stream, indent=2)
    print(f"{len(rigid)} of {sum(census.values())} maps have dimension one.")


if __name__ == "__main__":
    main()
