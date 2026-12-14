"""Rebuild the explorer index from dist/host.js; requires Python 3 and a C++17 compiler."""

import base64
from collections import defaultdict
from itertools import combinations, product
import json
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
DIST = ROOT / 'output/dodecahedral-explorer/dist'
LOW_BITS = 14
EXPECTED = {(0, 0): 13408748, (0, 1): 8176048, (0, 2): 1334856, (0, 3): 44736,
            (1, 0): 828, (1, 1): 48, (2, 0): 30, (3, 0): 10}


def subsets(points):
    points = sorted(points)
    return sorted(s for size in range(len(points) + 1) for s in combinations(points, size))


def orbit_reps(candidates, stabilizer, transform):
    seen = set()
    for x in candidates:
        if x in seen:
            continue
        images = [(g, transform(x, g)) for g in stabilizer]
        seen.update(y for _, y in images)
        yield x, [g for g, y in images if y == x]


def orbit_weights(permutations, n):
    # The coefficient of z^k in the cycle-index substitution counts k-edge orbits.
    totals = [0] * (n + 1)
    for perm in permutations:
        pending = set(range(n))
        poly = [1] + [0] * n
        while pending:
            i = min(pending)
            length = 0
            while i in pending:
                pending.remove(i)
                i = perm[i]
                length += 1
            for k in range(n, length - 1, -1):
                poly[k] += poly[k - length]
        totals = [x + y for x, y in zip(totals, poly)]
    assert all(x % len(permutations) == 0 for x in totals)
    return [x // len(permutations) for x in totals]


def placements(host):
    syms = host['symmetries']
    panels = range(len(host['normals']))
    edges = [tuple(e) for e in host['edges']]
    labels = {e: i for i, e in enumerate(edges)}
    edge_perms = [[labels[tuple(sorted((g[a], g[b])))] for a, b in edges] for g in syms]
    neighbors = [{i} | {b for a, b in edges if a == i} | {a for a, b in edges if b == i} for i in panels]

    def image(points, g):
        return tuple(sorted(syms[g][i] for i in points))

    def hood(points):
        return set().union(*(neighbors[i] for i in points))

    def perimeter(points):
        return {i for i, (a, b) in enumerate(edges) if a in points or b in points}

    independent = [s for s in subsets(panels) if all(a not in neighbors[b] for a, b in combinations(s, 2))]
    for seats, group_u in orbit_reps(independent, range(len(syms)), image):
        allowed = set(panels) - hood(seats)
        centers = [m for m in independent if hood(m) <= allowed]
        for cut, group_t in orbit_reps(subsets(seats), group_u, image):
            for modified, group_m in orbit_reps(centers, group_t, image):
                required = hood(modified)
                deep = sorted(tuple(sorted(required.union(s))) for s in subsets(allowed - required))
                phase_assignments = product(range(3), repeat=len(modified))

                def phase_image(phases, g):
                    return tuple(phase for _, phase in sorted(zip((syms[g][i] for i in modified), phases)))

                for phases, group_p in orbit_reps(phase_assignments, group_m, phase_image):
                    for collapsed, group_d in orbit_reps(deep, group_p, image):
                        forced = perimeter(collapsed)
                        free = sorted(set(range(len(edges))) - forced - perimeter(seats))
                        compressed = {e: i for i, e in enumerate(free)}
                        unique = {}
                        for g in group_d:
                            perm = tuple(compressed[edge_perms[g][e]] for e in free)
                            unique.setdefault(perm, g)
                        counts = orbit_weights(unique, len(free))
                        identity = tuple(range(len(free)))
                        assert identity in unique
                        del unique[identity]
                        yield (dict(U=seats, T=cut, M=modified, phases=phases, D=collapsed,
                                    forced=sorted(forced), free=free, counts=counts,
                                    actions=list(unique.values())), list(unique))


def put_varint(data, number):
    while number >= 128:
        data.append((number & 127) | 128)
        number >>= 7
    data.append(number)


def encode_buckets(rows):
    data = bytearray()
    for row in rows:
        put_varint(data, len(row))
        previous = 0
        for high, count in row:
            put_varint(data, high - previous)
            put_varint(data, count)
            previous = high
    return base64.b64encode(data).decode('ascii')


def add_buckets(rows, tmp):
    helper = tmp / 'prefixes'
    subprocess.run(['c++', '-std=c++17', '-O3', str(Path(__file__).with_suffix('.cpp')), '-o', str(helper)], check=True)
    large = [(group, perms) for group, perms in rows if len(group['free']) > LOW_BITS and perms]
    request = []
    for group, perms in large:
        request.append(f"{len(group['free'])} {len(perms)} {LOW_BITS}")
        request += [' '.join(map(str, perm)) for perm in perms]
    result = subprocess.run([str(helper)], input='\n'.join(request), text=True, capture_output=True, check=True)
    lines = iter(result.stdout.splitlines())
    for group, _ in large:
        bins = [[] for _ in group['counts']]
        for line in lines:
            if line == 'end':
                break
            high, *low_counts = map(int, line.split())
            for k, count in enumerate(low_counts, start=high.bit_count()):
                if count:
                    bins[k].append((high, count))
        assert [sum(c for _, c in bin_) for bin_ in bins] == group['counts']
        group['buckets'] = encode_buckets(bins)
    assert next(lines, None) is None


def main():
    host = json.loads((DIST / 'host.js').read_text().split('globalThis.host = ', 1)[1].strip().rstrip(';'))
    rows = list(placements(host))
    groups = defaultdict(list)
    totals = defaultdict(int)
    for group, _ in rows:
        key = len(group['M']), len(group['U'])
        groups[','.join(map(str, key))].append(group)
        totals[key] += sum(group['counts'])
    print('Placement groups and orbit totals:', [(key, len(groups[f'{key[0]},{key[1]}']), count) for key, count in sorted(totals.items())], flush=True)
    assert sum(totals.values()) == 22965304
    assert dict(totals) == EXPECTED
    with tempfile.TemporaryDirectory() as directory:
        add_buckets(rows, Path(directory))
    payload = dict(lowBits=LOW_BITS, groups=groups)
    output = DIST / 'atlas-data.js'
    output.write_text('// Generated by research/parquet_dodecahedral_explorer_index.py\n' +
                      'globalThis.atlasIndexData=' + json.dumps(payload, separators=(',', ':')) + ';\n')
    print(f'{output.stat().st_size:,} bytes, {len(rows)} placement groups')


if __name__ == '__main__':
    main()
