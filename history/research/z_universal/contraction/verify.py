"""Independent contraction test for p=11,12, without 4^4 or 53333.

No saved maps or dihedral tables are read. Standard output is JSON.
"""

import json
import sys
from pentagon import grid, ordinary, rings, P, V, U
from cycles import angular, p_rows, check
from join import fixed_point


def run(n):
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    grid(n)
    raw = set(p_rows(True))
    regular = {r for r in raw if all(ordinary(w) for w, _ in r)}
    assert regular
    result = {
        "resolution": n,
        "ordinary_P_rings": len(list(rings())),
        "ordinary_after_link_test": len(regular),
        "exceptional_after_link_test": len(raw - regular),
        "cases": {},
    }
    for name, ex in [
        ("ordinary", ()),
        ("356", (V, P, U)),
        ("3335", (V, V, V, P)),
        ("366", (V, U, U)),
        ("3336", (V, V, V, U)),
        ("33333", (V,) * 5),
    ]:
        # A covered exception can occur only once in a pentagon ring.
        pool = {r for r in raw if all(ordinary(w) or tuple(sorted(w)) == ex for w, _ in r)}
        rows, stages = fixed_point(pool, ex if P not in ex else None)
        # No ring remains for a covered exceptional vertex.
        assert not rows[0] - regular
        if name in ("ordinary", "33333"):
            assert rows[0] and rows[3]
        if name in ("366", "3336"):
            assert not any(rows)
        assert check(rows), name
        words = {f: sorted({angular(r) for r in part}) for f, part in zip("PTAZ", rows)}
        assert all("33333" not in w for w in words["Z"])
        result["cases"][name] = dict(
            counts={f: len(part) for f, part in words.items()},
            stages=stages,
            words=words,
            agreement=True,
        )
    return result


if __name__ == "__main__":
    print(json.dumps(run(int(sys.argv[1]) if len(sys.argv) > 1 else 8192), indent=2))
