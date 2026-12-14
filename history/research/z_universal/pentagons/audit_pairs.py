"""Check the saved twelve-pentagon, paired-long-base Buckygen output.

Run from the project root with python3 research/z_universal/pentagons/audit_pairs.py.
No PP catalogue is used. The generator's prefilter totals are read from its log.
All retained records are independently checked and counted up to reflection.
"""
import collections
import gzip
import hashlib
import itertools
import json
from pathlib import Path

WORK = Path('output/z-universal/pentagons')


def maps(raw):
    """Decode Buckygen's unheaded planar code for orders below 255."""
    i = 0
    while i < len(raw):
        start, n = i, raw[i]
        i += 1
        assert 53 <= n <= 92
        rot = []
        for _ in range(n):
            j = raw.index(0, i)
            rot.append(tuple(a - 1 for a in raw[i:j]))
            i = j + 1
        yield rot, hashlib.sha256(raw[start:i]).hexdigest()


def audit(rot):
    n = len(rot)
    for x, r in enumerate(rot):
        assert len(r) in (5, 6) and len(set(r)) == len(r) and x not in r
        assert all(0 <= y < n and x in rot[y] for y in r)
        # Consecutive neighbors in cyclic order must give oriented triangles.
        for i, y in enumerate(r):
            assert rot[y][rot[y].index(x) - 1] == r[(i + 1) % len(r)]
    assert sum(map(len, rot)) == 6*n - 12
    p = {x for x, r in enumerate(rot) if len(r) == 5}
    assert len(p) == 12 and all(p.isdisjoint(rot[x]) for x in p)
    covered = set().union(*(rot[x] for x in p))
    h = set(range(n)) - p - covered
    assert all(covered.issuperset(rot[x]) for x in h)
    assert 40 <= len(covered) <= 60 and 1 <= 2*len(h) <= len(covered) - 20
    return p, h


def canonical(rot, p):
    """Unlabelled map code. Root at a pentagon center, with either orientation.

    To save work keep only root flags giving the lexicographically least
    sequence of nearby counts of incident pentagons, an invariant restriction.
    """
    incidence = [len(p.intersection(r)) for r in rot]
    roots = []
    for x in p:
        r = rot[x]
        for i in range(5):
            for sign in (-1, 1):
                nearby = tuple(incidence[r[(i + k*sign) % 5]] for k in range(5))
                roots.append((nearby, x, r[i], sign))
    least = min(roots)[0]

    def encode(x, y, sign):
        # At each new vertex begin its cyclic list with the edge to its parent.
        ids = [0] * len(rot)
        ids[x] = 1
        queue = [(x, y)]
        code = bytearray()
        for a, parent in queue:
            r = rot[a]
            k = r.index(parent)
            for j in range(len(r)):
                b = r[(k + sign*j) % len(r)]
                if not ids[b]:
                    queue.append((b, a))
                    ids[b] = len(queue)
                code.append(ids[b])
            code.append(0)
        assert len(queue) == len(rot)  # connected, hence a sphere by Euler
        return bytes(code)

    return min(encode(x, y, sign) for key, x, y, sign in roots if key == least)


def proper(a, b):
    """Two distinct facets may meet only in a vertex or in an entire side."""
    both = set(a).intersection(b)
    if len(both) != 2:
        return len(both) < 2
    x, y = both
    return all((f.index(x)-f.index(y)) % len(f) in (1, len(f)-1) for f in (a, b))


def diameters(rot, p, h):
    """Necessary incidence test only. Ignore all metric conditions."""
    pentagons = [rot[x] for x in p]
    if any(not proper(a, b) for a, b in itertools.combinations(pentagons, 2)):
        return 'pentagon_intersection'
    domains = []
    for x in h:
        choices = []
        r = rot[x] * 2
        for i in range(3):
            # An edge in the triangulation is an original side or the
            # diagonal of an A. Neither can join the ends of a new seam.
            if r[i + 3] in rot[r[i]]:
                continue
            pair = (r[i:i+4], r[i+3:i+7])
            if all(proper(z, f) for z in pair for f in pentagons):
                choices.append(pair)
        if not choices:
            return 'empty_diameter_domain'
        domains.append(choices)
    domains.sort(key=len)

    def feasible(i, faces):
        if i == len(domains):
            return True
        return any(all(proper(z, f) for z in pair for f in faces)
                   and feasible(i+1, faces+pair) for pair in domains[i])

    return 'incidence_pass' if feasible(0, ()) else 'incompatible_diameters'


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions for this audit.')
    orders, cells, written = {}, {}, {}
    for line in (WORK/'paired.log').read_text().splitlines():
        row = line.split()
        if row[0] == 'order':
            n, tested, bounded, kept = map(int, row[1:])
            assert n not in orders and tested >= bounded >= kept
            orders[n] = tested, bounded, kept
        elif row[0] == 'survive':
            v, m, kept = map(int, row[1:])
            assert (v, m) not in cells and kept > 0
            cells[v, m] = kept
        elif line.startswith('Number of fullerenes generated'):
            written[int(row[-3])] = int(row[-1])
    assert set(orders) == set(range(53, 93))
    assert written == {n: k for n, (_, _, k) in orders.items()}
    raw = gzip.decompress((WORK/'paired.pc.gz').read_bytes())
    by_n, by_v, by_vm, results = (collections.Counter() for _ in range(4))
    ids57, unique = [], set()
    for rot, digest in maps(raw):
        p, h = audit(rot)
        n, m = len(rot), len(h)
        v = n - 12 - m
        by_n[n] += 1
        by_v[v] += 1
        by_vm[v, m] += 1
        code = canonical(rot, p)
        assert code not in unique
        unique.add(code)
        results[diameters(rot, p, h)] += 1
        if v == 57:
            ids57.append(digest)
    assert by_vm == cells
    assert all(by_n[n] == k for n, k in written.items())
    record = dict(
        planar_code_sha256=hashlib.sha256(raw).hexdigest(),
        logged_ipr=sum(t for t, b, k in orders.values()),
        logged_within_bounds=sum(b for t, b, k in orders.values()),
        checked_maps=sum(by_n.values()), unique_up_to_reflection=len(unique),
        maps_by_original_vertices={v: by_v[v] for v in range(40, 61)},
        diameter_incidence_test=dict(results), v57_raw_sha256=sorted(ids57),
    )
    data = json.dumps(record, indent=2)
    (WORK/'paired_audit.json').write_text(data+'\n')
    print(data)


if __name__ == '__main__':
    main()
