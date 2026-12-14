"""Optional external check of the range of the theorems. Never used for pruning."""

from collections import Counter, defaultdict
from pathlib import Path
import gzip
import json
from pentagon import full

out = Path(__file__).resolve().parents[3] / "output"
data = json.loads((out / "z-universal/contraction/verified.json").read_text())
cases = data["cases"]


def sign(w):
    return min(full(w))


def canonical(w):
    return min(sign(w), sign(w[::-1]))


def angles(t):
    turn = defaultdict(dict)
    faces = t["faces"]
    for vs, ws in faces:
        for i, v in enumerate(vs):
            turn[v][vs[i - 1]] = (vs[(i + 1) % len(vs)], str(ws[i]))

    def label(v, a):
        first = a
        s = ""
        for i in range(len(turn[v])):
            a, x = turn[v][a]
            s += x
        assert a == first
        return s

    return {v: canonical(label(v, next(iter(d)))) for v, d in turn.items()}, [
        (
            canonical("".join(map(str, ws))),
            sign(tuple(label(v, vs[i - 1]) for i, v in enumerate(vs))),
        )
        for vs, ws in faces
    ]


def main():
    with gzip.open(
        out / "parquet-small-z-4455-search/pass-z-final/pass-z-catalogue.json.gz"
    ) as file:
        ts = json.load(file)["types"]
    counts = Counter()
    outside = Counter()
    for t in ts.values():
        p = sum(len(f[0]) == 5 for f in t["faces"])
        if p < 11:
            continue
        assert p in (11, 12)
        stars, rows = angles(t)
        kinds = set(stars.values())
        if any(f == "4444" for f, r in rows):
            assert sum(f == "4444" for f, r in rows) == 10
            group = "rectangle"
        elif "33335" not in kinds:
            which = "ordinary" if p == 12 else "33333"
            if p == 11:
                assert "33333" in kinds
            words = cases[which]["words"]
            for f, r in rows:
                key = {"333": "T", "55555": "P", "3366": "Z", "3636": "A"}[f]
                assert any(sign(tuple(w)) == r for w in words[key]), (p, f, r)
            group = "no 53333"
        elif not kinds & {"556", "3356"}:
            if p == 11:
                assert "33333" in kinds
            group = "local proof"
        else:
            group = "other"
            outside.update(stars.values())
        counts[p, group] += 1
    print("Optional check against saved types, by first applicable result")
    for (p, k), n in sorted(counts.items()):
        print(p, k, n)
    print("Total", sum(counts.values()))
    print("Other stars", dict(outside))


if __name__ == "__main__":
    main()
