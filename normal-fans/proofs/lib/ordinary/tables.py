"""Single-chamber tests on the full polar menu, and tables for the first roots."""

from pathlib import Path
from runpy import run_path
from shutil import copyfile
import inventory as inv
import search
from metric import C, S, R

front = inv.OUT


def decode(w):
    return tuple(ord(c) - 48 for c in w)


def span(w, z):
    i, j = w[:2]
    return C[i] * C[j] - S[i] * S[j] * z


def constraints(w, z):
    g = span(w, z)
    if len(w) == 5:
        # Analytic bound for a strict pentagon. Ignore its other constraints.
        return (R(1) / 2 - g,)
    i, j, k, l = w
    b = C[k] * C[l]
    r = S[k] * S[l]
    return (
        g - b + r,
        b + r - g,
        (C[i] - g * C[j]) * S[k] + (C[l] - g * C[k]) * S[j],
        (C[j] - g * C[i]) * S[l] + (C[k] - g * C[l]) * S[i],
    )


def interval(w, marked=False):
    # Open interval lo < z < hi, or an exact point for a triangle.
    if len(w) == 3:
        i, j, k = w
        z = (C[i] * C[j] - C[k]) / (S[i] * S[j])
        return z, z
    lo, hi = R(-1), R(1)

    def row(t):
        cs = constraints(w, t)
        return cs + (span(w, t) - R(1) / 2,) if marked else cs

    for a, c in zip(row(R(0)), row(R(1)), strict=True):
        b = c - a
        if b.sgn() == 0:
            if a.sgn() != 1:
                return None
        elif b.sgn() == 1:
            if (a + b * lo).sgn() != 1:
                lo = -a / b
        elif (a + b * hi).sgn() != 1:
            hi = -a / b
    if (hi - lo).sgn() == 1:
        return lo, hi


def overlaps(I, J):
    a, b = I
    c, d = J
    return (b - c).sgn() == 1 and (d - a).sgn() == 1


def compass(w):
    return tuple(3 if k == 6 else k for k in w[:2])


def separation(words):
    W = [decode(w) for w in words]
    possible = {w: interval(w) for w in W}
    short = {w: I for w in W if len(w) == 4 and (I := interval(w, True))}
    assert all(possible.values())
    contacts = 0
    for w, I in short.items():
        i, j, k, l = w
        assert (i == j and k == l and 3 in (i, k) and max(i, k) <= 5) or (
            i == k and j == l and 3 in (i, j) and max(i, j) <= 5
        )
        for u, J in possible.items():
            if compass(u) != compass(w) or not overlaps(I, J):
                continue
            # Same endpoint labels imply exactly the same marked span.
            assert len(u) == 4 and u[:2] == w[:2] and u in short, (w, u)
            if i != j:
                assert u == w
            contacts += 1
    print(len(W), "readings;", len(short), "marked readings;", contacts, "ordered contacts")


def strict(q, z, C, S):
    """Can a strict polar quadrilateral have first wall cosine z?"""
    a, b, c, d = q
    g = C[a] * C[b] - S[a] * S[b] * z
    # The opposite triangle and the two angle sums at the diagonal ends.
    h = g - C[c] * C[d]
    if any((S[c] * S[d] + t).sgn() != 1 for t in (h, -h)):
        return False
    return all(
        ((C[i] - g * C[j]) * S[k] + (C[l] - g * C[k]) * S[j]).sgn() == 1 for i, j, k, l in (q, (b, a, d, c))
    )


def exact_table(stream, words, priority):
    """One-based cosine indices, 0 for no implication, -1 for impossible."""
    # Use a fresh pool so the table is independent of earlier solver calls.
    geom = run_path(str(front / "core/metric.py"))
    polygon, C, S = (geom[k] for k in ("polygon", "C", "S"))
    triangles = {w: polygon(decode(w)) for w in words if len(w) == 3}
    values = tuple(geom["pool"])
    t, leg = len(values), triangles["566"][0]
    assert polygon((5, 3, 5, 3), leg) == (leg,) * 4
    assert S[3] * S[5] * values[leg] - C[3] * C[5] == (geom["R"](5).sqrt() + 1) / 4
    print(-1, len(words), *words, file=stream)
    print(t, file=stream)
    for w in words:
        if len(w) == 3:
            print(*(i + 1 for i in triangles[w]), file=stream)
        elif len(w) == 4:
            for z in values:
                print("0 0 0 0" if strict(decode(w), z, C, S) else "-1 -1 -1 -1", file=stream)
        else:
            # The only pentagon query specialized here is two adjacent 566
            # legs. The remaining adjacent and separated entries stay open.
            rows = ["0 0 0 0 0\n"] * (2 * t * t)
            try:
                polygon(decode(w), leg, leg)
            except geom["Reject"]:
                rows[t * leg + leg] = "-1 -1 -1 -1 -1\n"
            stream.writelines(rows)
    print(*(priority.get(w, 10_000_000) for w in words), file=stream)


def tables(folder, words, priority):
    """Emit the worker input, including certified dyadic equator bounds."""
    from flint import ctx, arb, fmpq

    folder = Path(folder)
    with (folder / "words").open("w") as stream:
        exact_table(stream, words, priority)
    with ctx.workprec(160):
        arcs = []
        for m in range(4, 31, 2):
            z = arb.cos_pi_fmpq(fmpq(2, m)) * (1 << 44)
            a = int(float(z))
            assert a - 2 < z < a + 2
            arcs.append(f"  {{{m},{a-2},{a+2}}}")
        for m, h in ((3, 333333), (4, 577350), (5, 794654), (8, 577350), (10, 794654)):
            t = fmpq(1 if m < 8 else 2, m)
            assert 10**6 * arb.cos_pi_fmpq(t) > h * arb(3).sqrt() * arb.sin_pi_fmpq(t)
    header = "struct Arc {int m; Int l,h;};\nconstexpr Arc belt[]={\n"
    (folder / "belt.hpp").write_text(header + ",\n".join(arcs) + "\n};\n")


def prepare(folder, words, priority, jobs):
    """Use the same prefix ledger and traversal as the remaining disk jobs."""
    folder.mkdir(exist_ok=True, parents=True)
    for name in "compare dyadic exact fast gaps hull jobs least".split():
        copyfile(front / "ordinary/common" / f"{name}.hpp", folder / f"{name}.hpp")
    for src in (inv.HERE / "early").iterdir():
        if src.suffix in (".cpp", ".hpp"):
            copyfile(src, folder / src.name)
    for name in ("search.py", "dedup.cpp"):
        copyfile(inv.HERE / name, folder / name)
    tables(folder, words, priority)
    roots = [f"{n} {r}" for n, r in jobs]
    search.write(folder / "job.json", dict(name="early", roots=roots))


def check_base(reps):
    """Check the inputs of the two searches without pentagons.
    The 388 and 3(10)(10) roots are covered by symmetric bisection.
    """
    from flint import ctx

    with ctx.workprec(205):
        t = run_path(str(front / "ordinary/base/grow.py"))
        q = run_path(str(front / "ordinary/base/enumerate_quads.py"))
        assert set(map(decode, reps)) == t["allwords"]
        assert t["W"] == {decode(w) for w in reps - {"388", "3::"} if len(w) < 5}
        assert set(t["roots"]) == {w for w in t["W"] if len(w) == 3}
        assert set(map(q["canon"], q["allwords"]())) == {w for w in t["W"] if len(w) == 4}
