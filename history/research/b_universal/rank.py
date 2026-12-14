"""Diagnostic on the archived ordinary cores and on their fully fused maps.

Run with python3.10 research/b_universal/rank.py. No geometric feasibility
or completeness is inferred from the archive. The signed variations fix
every side of a pentagon or of an equiangular polygon with >= 8 sides.
An inserted edge takes variation zero, hence the test lifts from either
contracted map to every opening. It does not require a positive metric on
the contracted map.
"""
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path

from fusion import fuse


ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT / "output/parquet-pass-b-union/residual-core-codes.json.gz"
OUTPUT = ROOT / "output/b-universal/rank.json"


def cycles(perm):
    seen = set()
    for start in range(len(perm)):
        if start in seen:
            continue
        i, cycle = start, []
        while i not in seen:
            cycle.append(i)
            seen.add(i)
            i = perm[i]
        assert i == start
        yield cycle


def system(code):
    """Two integer closure rows per unprotected face, one column per free edge."""
    label, following, twin = zip(*code)
    edges = [min(i, j) for i, j in enumerate(twin)]
    faces = list(cycles(following))
    protected = [f for f in faces if label[f[0]] in (5, 8, 10, 12, 16, 20)]
    assert all(all(label[i] == len(f) for i in f) for f in protected)
    frozen = {edges[i] for f in protected for i in f}
    rows = []
    for face in faces:
        if face in protected:
            continue
        # Use an orthogonal basis on R, a 60 degree basis on T,A,Z,B,H.
        rectangle = label[face[0]] == 4
        x, y = 1, 0
        a, b = {}, {}
        for i in face:
            e = edges[i]
            if e not in frozen:
                if x:
                    a[e] = x
                if y:
                    b[e] = y
            k = label[following[i]]
            if rectangle:
                assert k == 4
                x, y = -y, x
            else:
                assert k in (3, 6)
                for _ in range(6 // k):
                    x, y = -y, x + y
        assert (x, y) == (1, 0)
        rows.extend([a, b])
    return len(protected), len(code) // 2 - len(frozen), rows


def rank(rows, prime=None):
    """Fraction-free elimination over the integers, optionally reduced mod p."""
    pivots = {}
    for row in rows:
        while row:
            x = min(row)
            if x not in pivots:
                pivots[x] = row
                break
            b = pivots[x]
            next_row = {}
            for i in row.keys() | b.keys():
                t = b[x] * row.get(i, 0) - row[x] * b.get(i, 0)
                if prime:
                    t %= prime
                if t:
                    next_row[i] = t
            row = next_row
    return len(pivots)


def summarize(maps):
    by_label, nullity, weighted = Counter(), Counter(), Counter()
    groups = {s: Counter() for s in ("none", "two", "other")}
    mismatches = 0
    for code, multiplicity in maps.items():
        protected, n, rows = system(code)
        r = rank(rows)
        if r != rank(rows, 1000000007):
            mismatches += 1
        k = n - r
        assert k >= 0
        nullity[k] += 1
        weighted[k] += multiplicity
        groups[{0: "none", 2: "two"}.get(protected, "other")][k] += 1
        by_label[max(s[0] for s in code)] += 1
    return dict(distinct_maps=len(maps), by_maximum_label=by_label,
                exact_nullity=nullity, nullity_by_number_of_protected_faces=groups,
                nullity_weighted_by_ordinary_cores=weighted,
                ranks_differing_mod_1000000007=mismatches)


def main():
    raw = gzip.decompress(INPUT.read_bytes())
    ordinary = Counter(tuple(map(tuple, x)) for x in json.loads(raw).values())
    assert all(v == 1 for v in ordinary.values())
    fused = Counter(fuse(x) for x in ordinary)
    report = dict(input=str(INPUT.relative_to(ROOT)), uncompressed_sha256=sha256(raw).hexdigest(),
                  scope="Diagnostic only. Signed lengths fixing the sides of C5,C8,C10,C12,C16,C20.",
                  ordinary=summarize(ordinary), fused=summarize(fused))
    content = json.dumps(report, indent=2, sort_keys=True) + "\n"
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(content)
    print(content, end="")


if __name__ == "__main__":
    main()
