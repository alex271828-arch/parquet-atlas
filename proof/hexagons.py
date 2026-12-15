"""Pass 23 develops the seven-word angular bases into hexagon types.

Use the contraction and inverse lemmas of pass B before restricting the
alphabet to T,R,P,A,Z,H. A B can occur in a base or core and disappear
in its descendant. On a triangular-grid face the number of acute
corners plus the number of sides is six. An opening replaces one acute
corner on each bank by two obtuse ones. Thus the final test is
that no face has one remaining acute corner and some face has none.

Every H descends from a triangular-grid face. The only new faces of
the inverse operations are rectangles and pentagons. If its ancestor
already has six sides, root the base at the first eligible H or B.
The first seven-word traversal of pass B defers three H roots, which
we traverse here. Otherwise every acute corner of the ancestor must
be cut. All B roots were traversed in pass B. For an ancestor T, A
or Z the marked traversal permits one exemption and still allows
cutting the exempt corner. It therefore covers this case too, including
bases containing neither B nor H. Use the raw union before B-specific
screening, with overlap removed by canonicalization.

An independent interval restriction of the mixed dimer H collar.

At 3,3,5 and the reverse 5,3,3 corner of H the transfers are inverse.
The adjacent triangle-sector panels therefore have equal basal fold
cosines x. Write y=D(x) on the pentagonal panel between them. At the
next 3,5,3 corner the transfer M is an involution. The other two
triangle-sector panels have m=M(x) and their pentagon has D(m).

Take a panel of fold x adjacent to a corner pentagon of the seed. Its
spoke cosines at the other end of the two side edges are u (by the
3,3,5 corner) and v (by the 3,5,3 corner). Each follows from equality
of the two expressions for a spherical diagonal.

The panel has both basal sectors 3, so is Z or T. If Z, the far sector
6 and the neighboring pentagon sector 5 leave less than 132 degrees.
Missing sectors span at most 120 degrees, by the 3,4,5,6 alphabet.
If T, the known fan at the tip is i,3,5 for i=3 or 6. The same argument
bounds its gap by 120 or 60 degrees, respectively. Directly coinciding
end rays are covered too. The calculation uses both symmetric panels.
"""

from hashlib import sha256
import gzip
import json
from multiprocessing import get_context
from pathlib import Path
from tempfile import TemporaryDirectory

import angular
from b_inverse import _maps, _summary
import links
import pass_b
import phase
import reduction as r
import screening
import unit_metric


from belts import (
    DEN,
    ONE,
    FREE,
    _add,
    _advance,
    _div,
    _meet,
    _mul,
    _root,
    _square,
    _sub,
    _trig,
    hinge_bound,
)
from domains import _mask, _pieces


def _panel(m, y):
    c, s = _trig("6")
    a, b = _trig("3")
    d, e = _trig("5")
    u = _div(_sub(_add(_mul(c, d), _mul(_mul(s, e), y)), _square(a)), _square(b))
    v = _div(_sub(_add(_mul(c, a), _mul(_mul(s, b), m)), _mul(a, d)), _mul(b, e))
    u, v = _meet(u, FREE), _meet(v, FREE)
    if u[0] > u[1] or v[0] > v[1]:
        return False
    if _add(_mul(c, d), _mul(_mul(s, e), v))[1] >= c[0]:
        return True
    # Dot product of the extreme rays of the i,3,5 fan with folds u,v.
    h = _mul(_root(_sub(ONE, _square(u))), _root(_sub(ONE, _square(v))))
    side = _add(_mul(a, d), _mul(_mul(b, e), v))
    ortho = _add(_mul(u, _sub(_mul(b, d), _mul(_mul(a, e), v))), _mul(e, h))
    return any(
        _add(_mul(p, side), _mul(q, ortho))[1] >= limit[0]
        for (p, q), limit in (((a, b), c), ((c, s), a))
    )


def _mixed_masks():
    # Traverse the whole physical domain of x. No numerical proposals.
    three = five = 0
    pieces = list(_pieces(_meet(hinge_bound("6533"), hinge_bound("6353"))))
    while pieces:
        x = pieces.pop()
        m = _meet(_advance("6353", x), hinge_bound("6533"))
        if m[0] > m[1]:
            continue
        y = _advance("6533", x)
        if y[0] > y[1] or not _panel(m, y):
            continue
        other = _advance("6533", m)
        if other[0] > other[1] or not _panel(x, other):
            continue
        if x[1] - x[0] > DEN >> 18:
            k = sum(x) // 2
            pieces.extend([(x[0], k), (k, x[1])])
        else:
            # Retain every unresolved interval. x and m play symmetric roles.
            three |= _mask(x)
            five |= _mask(y)
    return three, five


def _tighten(rings, cells, info):
    first, end = info["ordered"], info["roots"]
    mixed = ("6335", "6353", "6533") * 2
    i = rings.index(mixed, first, end)
    if any(len(r) == 5 and r[0][0] != "5" for r in rings[first:]):
        raise ValueError("A B facial neighbor would invalidate the tip test")
    three, five = _mixed_masks()
    cells[i] = [
        mask & (five if s[-1] == "5" else three) for s, mask in zip(mixed, cells[i], strict=True)
    ]


def _suffix(folder, work, binary, workers, collect, verify, replay):
    stars, rings, cells, info = pass_b.seven_menu()
    first, end = info["ordered"], info["roots"]
    if not first < end or not all(len(row) == 6 for row in rings[first:end]):
        raise ValueError("Expected deferred H collars")
    _tighten(rings, cells, info)
    pins, groups = pass_b.tables(stars, rings, cells, info, work / "hex-inputs")
    name, _, table, _ = groups[1]
    if name != "marked":
        raise ValueError("Expected the suffix table")
    # Use the suffix table in ordinary least-collar order with no marked cuts.
    scope = ("hex", None, 0, end - first, 0, "ordered")
    ledger, lines, counts = angular.worker_group(
        scope,
        table,
        pins,
        folder,
        work if collect is None else Path(collect),
        binary,
        workers,
        collect=collect is not None,
        verify=verify,
        replay=replay,
    )
    with get_context("spawn").Pool(min(8, workers)) as pool:
        codes = pass_b.unmark(lines, stars, table, None, counts, pool)
    return codes, dict(
        roots=end - first,
        nodes=sum(row[1] for row in ledger),
        rooted=len(lines),
        unrooted=len(codes),
        table_sha256=sha256(table).hexdigest(),
        pins_sha256=sha256(pins).hexdigest(),
    )


def _requests(t, cuts):
    """A hexagon requires positive corrections at every old acute corner."""
    return {
        frozenset(cuts[d] for d in f if t.label[d] == 3)
        for f in t.faces
        if t.label[f[0]] in (3, 6) and all(t.label[d] == 6 or d in cuts for d in f)
    }


def _screen(code, cache, proc, saved):
    t = r.CoreTopology(code)
    if r.wheels(t) or r.fuse(code) != code or r.suppress(code) != code:
        return "not reduced", None
    cuts, _, _ = screening.slots(t, code, len(code) // 2)
    if not _requests(t, cuts):
        return "no possible H", None
    if not r.valid(t):
        return "local fold conflict", None
    # Opposite-ray folds are not yet prescribed on this angular base.
    # Reject only an interval exclusion or an exactly checked flat witness.
    fans, n = r.fans_of(t)
    if saved is None:
        tag, proof = screening._weak(fans, n, cache, proc)
    elif saved[0] == "flat":
        tag, proof = saved
    else:
        tag = "interval" if screening._interval(proc, fans, n) is None else None
        proof = None
    if tag == "flat":
        assert links.verify(fans, n, proof)
    return tag or "screened", proof


def _potential(code):
    """Necessary corrected lengths, including the wheel perturbation of pass B."""
    t = r.CoreTopology(code)
    edge = {d: i for i, d in enumerate(d for d, e in enumerate(t.twin) if d < e)}
    cuts, wheels, n = screening.slots(t, code, len(edge))
    choices = _requests(t, cuts)
    cols = phase.equations(t, edge, cuts, wheels, n)
    required = set(edge.values())
    if len(choices) > 1 and not phase.feasible(cols, required, set()):
        return False
    return any(
        phase.feasible(cols, required | yes, set())
        for yes in sorted(choices, key=lambda s: (len(s), sorted(s)))
    )


def _supports(t, allowed):
    """Branch once per contact, finishing the most constrained face first."""

    def visit(yes, no, faces, hexagon):
        rest = []
        pivot = None
        for acute, sites in faces:
            free = sites - yes - no
            if free:
                rest.append((acute, sites))
                if pivot is None or len(free) < len(pivot):
                    pivot = free
                continue
            left = acute - len(yes & sites)
            if left == 1:
                return
            hexagon |= left == 0
        if not rest:
            if hexagon:
                yield yes
            return
        v = min(pivot)
        yield from visit(yes | {v}, no, rest, hexagon)
        yield from visit(yes, no | {v}, rest, hexagon)

    faces = []
    for f in t.faces:
        if t.label[f[0]] in (3, 6):
            acute = {t.vid[d] for d in f if t.label[d] == 3}
            faces.append((len(acute), acute & allowed))
    yield from visit(set(), set(), faces, False)


def _cores(b):
    if not _potential(b):
        return set()
    result = set()
    for m in r.variants(b):
        for c in r.restore(m):
            if c in result:
                continue
            t = r.CoreTopology(c)
            if next(_supports(t, set(t.optional)), None) is None or not r.valid(t):
                continue
            cols, slots = r.matrix(t)
            permanent = set(range(len(cols) - len(slots)))
            if phase.feasible(cols, permanent, set()) and r.base(c) == b:
                result.add(c)
    return result


def _core_fan(code, cache, proc, saved):
    t = r.CoreTopology(code)
    if 6 in t.label:
        return r._fan(t, cache, proc, saved)
    # On the equiangular alphabet a strict fan would give a unit-edge
    # realization. Certify a different convex hull of that metric if
    # the symmetric algebraic proposal does not succeed.
    fans, n = r.fans_of(t)
    if saved is None:
        try:
            candidate = cache.predict(fans, n) or screening.model(t)
        except (ValueError, AssertionError, ArithmeticError, StopIteration):
            candidate = None
        if candidate is None:
            tag, proof = "unit", unit_metric.seed(code)
        else:
            proof, flat = candidate
            tag = "flat" if flat else "strict"
    else:
        tag, proof = saved
    if tag == "unit":
        unit_metric.verify(code, proof)
    elif tag in ("flat", "strict"):
        assert bool(links.verify(fans, n, proof)) == (tag == "flat")
        cache.learn(fans, n, proof)
    else:
        raise ValueError("Invalid equiangular verdict")
    return tag, proof


def _openings(case):
    """Use only model 3535 folds and positive support modulo the full group."""
    c, cert = case
    t = r.CoreTopology(c)
    allowed = r.allowed(t, cert)
    pairs = {s[0]: tuple(d for d in s if t.label[d] == 3) for s in t.stars if s[0] in allowed}
    actions = list(r.vertex_actions(t))
    feasible = phase.balance(*r.matrix(t))
    maps = set()
    for sites in _supports(t, allowed):
        selected = tuple(sorted(sites))
        if any(selected > tuple(sorted(g[v] for v in selected)) for g in actions):
            continue
        if not feasible(selected):
            continue
        code = r.unsaturate(c, [pairs[v] for v in selected])
        if code in maps or r.contract(code) != (c, len(selected)):
            raise ValueError("Repeated or incorrectly recovered core")
        maps.add(code)
    return maps


def _develop(raw, folder, binary, workers, verify):
    _maps(folder / "raw.json.gz", raw, verify)
    bases = folder / "bases"
    initial = screening._run(folder, bases, workers, binary, verify, decide=_screen)
    selected = sorted(r.load_maps(bases / "bases.json.gz"))
    print(f"Hexagon search retained {len(selected):,} angular candidates", flush=True)
    with phase.pool(workers) as pool:
        parents = {}
        for b, cores in zip(selected, pool.imap(_cores, selected), strict=True):
            for c in cores:
                if c in parents:
                    raise ValueError("Core with two angular parents")
                parents[c] = b
    _maps(bases / "raw.json.gz", set(parents), verify)
    cores = folder / "cores"
    refined = screening._run(bases, cores, workers, binary, verify, decide=_core_fan)
    with gzip.open(cores / "certificates.jsonl.gz", "rt", encoding="ascii") as stream:
        cases = [
            (c, cert)
            for c, (_, tag, cert) in zip(sorted(parents), map(json.loads, stream), strict=True)
            if tag == "strict"
        ]
    cases.sort(key=lambda row: -len(r.CoreTopology(row[0]).optional))
    codes, contributing = set(), set()
    with phase.pool(workers) as pool:
        for (c, _), maps in zip(cases, pool.imap(_openings, cases), strict=True):
            if maps:
                contributing.add(c)
            if codes & maps:
                raise ValueError("Opening belongs to two cores")
            codes.update(maps)
    ancestors = {parents[c] for c in contributing}
    _maps(folder / "contributing-bases.json.gz", ancestors, verify)
    _maps(folder / "contributing-cores.json.gz", contributing, verify)
    report = dict(
        base_screen=initial,
        core_screen=refined,
        bases=len(ancestors),
        cores=len(contributing),
        maps=len(codes),
    )
    _summary(folder / "development.json", report, verify)
    print(
        f"Hexagons from {len(ancestors):,} bases and {len(contributing):,} cores, "
        f"{len(codes):,} types including standards",
        flush=True,
    )
    return codes


def enumerate_maps(
    workers=1, raw=None, *, folder=None, binary=None, collect=None, verify=False, replay=False
):
    """Return all unmarked maps including the standard families.

    raw is the shared, newly generated seven-word search/raw.json.gz or
    its decoded set. Without it also run those two traversals from scratch.
    collect points to a jobs directory containing hex/ for the extra roots.
    """
    from five import build_worker, configure

    configure()
    if workers < 1:
        raise ValueError("Expected at least one worker")
    if (verify and folder is None) or (replay and not verify):
        raise ValueError("Verification needs evidence, replay needs verification")
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        binary = Path(binary).resolve() if binary else build_worker(work)
        folder = Path(folder) if folder is not None else work / "evidence"
        if not verify:
            folder.mkdir(parents=True, exist_ok=True)
        if raw is None:
            shared = folder / "shared"
            pass_b.seven_search(
                shared,
                work / "b-inputs",
                work / "jobs",
                binary,
                workers,
                collect=False,
                verify=verify,
                replay=replay,
            )
            raw = shared / "raw.json.gz"
        shared = r.load_maps(Path(raw)) if isinstance(raw, (str, Path)) else set(raw)
        more, report = _suffix(folder, work, binary, workers, collect, verify, replay)
        report.update(shared=len(shared), overlap=len(shared & more))
        _summary(folder / "coverage.json", report, verify)
        return _develop(shared | more, folder, binary, workers, verify)
