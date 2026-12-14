"""Pentagon-free pass Z on T, A, Z. No catalogue input."""

from collections import Counter
from itertools import combinations
from pathlib import Path
import sys, json, subprocess, tempfile, time
import z3 as z

here = Path(__file__).resolve().parent
base = here.parents[2]
sys.path[:0] = [str(base / "pp40_blind"), str(base / "z_universal")]
from openings.canon import key
import hinge_decision as h
from hinge_decision import det
from hinge_symmetry import marked_orbits

sys.path.insert(0, str(base / "z_universal" / "openings"))
from direct import direct_length_test
from hinge_lengths import decide, verify
from metric import face_records


def parse(line):
    def unpack(word):
        v, w = word.split(":")
        return [
            [ord(c) - 97 for c in v],
            [6 if (int(w) >> i) & 1 else 3 for i in range(len(v))],
        ]

    return [unpack(z) for z in line.split()]


# A univariate certificate when direct cylindrical elimination struggles.
# Only a positive witness may come from this optional shortcut.
def rootcheck(ss, rels, cons, values):
    import sympy as sp

    syms = [sp.Symbol(str(x)) for x in ss]

    def read(e):
        if z.is_rational_value(e):
            return sp.Rational(e.numerator_as_long(), e.denominator_as_long())
        if z.is_const(e):
            return sp.Symbol(str(e))
        return {z.Z3_OP_ADD: sp.Add, z.Z3_OP_MUL: sp.Mul, z.Z3_OP_POWER: sp.Pow}[
            e.decl().kind()
        ](*(read(c) for c in e.children()))

    def simplify(poly):
        return sp.prod(
            f
            for f, m in sp.factor_list(poly)[1]
            if not any(f in [x - 1, x + 1] for x in syms)
        )

    rows = [simplify(read(z.simplify(e, som=True))) for e in rels]
    gb = sp.groebner(rows, *syms, order="grevlex", domain="QQ").fglm("lex")
    t = syms[-1]
    H = sp.Poly(gb[-1], t, domain="QQ")

    def reduced(e):
        return sp.Poly(gb.reduce(read(z.simplify(e, som=True)))[1], t, domain="QQ")

    # Check that the univariate parametrization solves every basis
    # equation identically modulo H, before testing the isolated root.
    images = {v: gb.reduce(v)[1] for v in syms}
    for eq in gb:
        if not sp.Poly(eq.xreplace(images), t, domain="QQ").rem(H).is_zero:
            raise ArithmeticError("invalid parametrization")
    positive = set()
    for c in cons:
        p = reduced(c.arg(0) - c.arg(1))
        if z.is_eq(c):
            if not p.is_zero:
                raise ValueError(p)
        elif z.is_lt(c):
            positive.add(-p)
        elif z.is_gt(c):
            positive.add(p)
        else:
            raise ValueError(c)
    for (a, b), _ in H.intervals(eps=sp.Rational(1, 10**15)):

        def pos(p):
            lo = hi = 0
            for x in p.all_coeffs():
                y = [v * w + x for v in (lo, hi) for w in (a, b)]
                lo = min(y)
                hi = max(y)
            return lo > 0

        if all(pos(p) for p in positive):
            return dict(
                root=str(t),
                polynomial=str(H.as_expr()),
                interval=[str(a), str(b)],
                cosines={
                    f"{x}-{y}": str(reduced(v).as_expr())
                    for (x, y), v in values.items()
                },
            )
    raise ValueError("no root")


def classify(F):
    faces = face_records([[v, [60 if x == 3 else 120 for x in w]] for v, w in F])
    # Homogeneous face closures with every edge strictly positive.
    edges = {(x, v[j - 1]) for v, w in F for j, x in enumerate(v) if x < v[j - 1]}
    if not direct_length_test(F, edges):
        return "lengths", None
    st = h.rings(faces)
    yes, certificate = decide(faces)
    assert yes and verify(faces, certificate)
    orb, _ = marked_orbits(faces)
    comps = h.affine_components(st, orb)
    if not comps:
        return "opposite folds", None
    values, free = comps
    cons = list(h.constraints(st, values))
    rels = []
    for u, (e, w) in st.items():
        n = len(e)
        G = [[h.ONE if j == k else None for j in range(n)] for k in range(n)]
        if n < 4:
            continue
        for j, y in enumerate(e):
            G[j][(j + 1) % n] = G[(j + 1) % n][j] = h.COS[w[j]]
            G[j - 1][(j + 1) % n] = G[(j + 1) % n][j - 1] = z.simplify(
                (3 * values[y] + (1 if w[j] == w[j - 1] else -1)) / 4
            )
        for J in combinations(range(n), 4):
            mat = [[G[a][b] for b in J] for a in J]
            rels.append(
                sum(
                    (-1) ** k
                    * mat[0][k]
                    * det(*[row[:k] + row[k + 1 :] for row in mat[1:]])
                    for k in range(4)
                )
            )
    solver = z.SolverFor("QF_NRA")
    solver.set(timeout=2000)
    solver.add(*cons, *[q == 0 for q in rels])
    status = solver.check()
    if status == z.unsat:
        return "link Gram", None
    if status == z.unknown:
        witness = rootcheck(free, rels, cons, values)
    else:
        m = solver.model()
        assert all(h.truth(m.eval(c, model_completion=True)) for c in cons)
        witness = dict(
            cosines={f"{a}-{b}": m.eval(v).sexpr() for (a, b), v in values.items()}
        )
    return "positive", dict(faces=F, lengths=certificate, folds=witness)


def run(output=None):
    if not __debug__:
        raise ValueError("Enable assertions")
    start = time.monotonic()
    output = output or base.parent / "output/z-universal/strict/pure"
    output.mkdir(exist_ok=True, parents=True)
    answers = []
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        plantri = Path(tmp) / "plantri"
        mark = Path(tmp) / "mark"
        subprocess.run(
            ["cc", "-O3", base / "vendor/plantri55/plantri.c", "-o", plantri],
            check=True,
        )
        subprocess.run(
            ["c++", "-std=c++17", "-O3", here / "mark.cpp", "-o", mark], check=True
        )
        for n in range(4, 13):
            with subprocess.Popen(
                [plantri, "-pa", "-f4", str(n)], stdout=subprocess.PIPE
            ) as producer:
                done = subprocess.run(
                    [mark],
                    stdin=producer.stdout,
                    text=True,
                    capture_output=True,
                    check=True,
                )
                if producer.wait() != 0:
                    raise RuntimeError("plantri failed")
            maps = {}
            for line in done.stdout.splitlines():
                F = parse(line)
                maps.setdefault(key(F), F)
            hosts, degree_ok, marked, passed = map(int, done.stderr.split())
            assert len(done.stdout.splitlines()) == passed
            counts = Counter()
            for F in maps.values():
                stage, entry = classify(F)
                counts[stage] += 1
                if entry:
                    answers.append(entry)
            row = dict(
                vertices=n,
                hosts=hosts,
                degree_ok=degree_ok,
                marked=marked,
                passed=passed,
                distinct=len(maps),
                decisions=counts,
            )
            rows.append(row)
            print(n, row, flush=True)
    counts = sum((r["decisions"] for r in rows), Counter())
    result = dict(
        rows=rows,
        totals={
            k: sum(r[k] for r in rows)
            for k in ("hosts", "degree_ok", "marked", "passed", "distinct")
        },
        decisions=counts,
        positive=len(answers),
        seconds=time.monotonic() - start,
    )
    (output / "types.jsonl").write_text("".join(json.dumps(x) + "\n" for x in answers))
    (output / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    print(counts, result["seconds"])
    return answers, result


if __name__ == "__main__":
    run()
