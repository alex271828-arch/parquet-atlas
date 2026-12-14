"""Build the pentagon-containing families of the strict, rectangle-free case.

Uses only the four-source code. No previous output, catalogue, or list of
acceptable maps or sites is read. Counts are observations after deduplication.
"""

from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import argparse, json, sys, time

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "openings"))
from sources import MODELS, choices, checked
from links import domains
from grow import compatible_maps, describe, expand
from orbits import symmetries
from canon import key
from direct import direct_length_test


def edges(vs):
    return zip(vs, vs[1:] + vs[:1])


def all_edges(fs):
    return {(i, j) for vs, _ in fs for i, j in edges(vs) if i < j}


def has_z(fs):
    return any(len(w) == 4 and w[0] != w[2] for vs, w in fs)


def signature(fs):
    corners = defaultdict(list)
    for vs, w in fs:
        for x, l in zip(vs, w):
            corners[x].append(l)
    return sum(len(v) == 5 for v, w in fs), sum(
        ls == [3] * 5 for ls in corners.values()
    )


def cap_cuts(fs):
    """Delete any independent set of centres of five doubled triangles."""
    eligible = sorted(
        x
        for x in {i for vs, w in fs for i in vs if i >= 100}
        if all(len(vs) == 3 and min(vs) >= 100 for vs, w in fs if x in vs)
    )
    if not eligible:
        return
    adj = all_edges(fs)
    group = [perm for perm, _, _ in symmetries(fs)]
    for size in range(1, len(eligible) + 1):
        for pick in combinations(eligible, size):
            if any(e in adj for e in combinations(pick, 2)):
                continue
            if pick == min(tuple(sorted(g[x] for x in pick)) for g in group):
                yield pick


def remove_caps(fs, pick):
    out = []
    rim = {x: {} for x in pick}
    for vs, w in fs:
        hit = set(pick).intersection(vs)
        if not hit:
            out.append((vs, w))
            continue
        (x,) = hit
        assert len(vs) == 3
        j = vs.index(x)
        rim[x][vs[(j + 1) % 3]] = vs[j - 1]
    for x, next_v in rim.items():
        vs = [min(next_v)]
        while next_v[vs[-1]] != vs[0]:
            vs.append(next_v[vs[-1]])
            assert len(vs) <= 5
        assert len(vs) == len(next_v) == 5
        out.append((vs, [5] * 5))
    return out


def parents():
    for name in MODELS:
        for sites in choices(name):
            if len(sites) < 6:
                continue
            result, error = checked(name, sites)
            if error:
                raise ArithmeticError((name, sites, error))
            fs, xyz = result
            cuts = list(cap_cuts(fs))
            if cuts:
                yield name, sites, fs, xyz, cuts


def opened_parents(stats):
    """Enforce all angular compatibility on the lifted map. Test lengths
    only after replacing the selected fans by pentagons."""
    seen = set()
    for name, sites, fs, xyz, cuts in parents():
        options = domains(fs, xyz)
        # Both ends of a strip must select the same kind.
        options = {
            v: [s for s in rows if all(x[0][2] != "R" for x in s.marks.values())]
            for v, rows in options.items()
        }
        for chosen in cuts:
            stats["parents"] += 1
            stats[f"parents_cut_{len(chosen)}"] += 1
        for row in compatible_maps(fs, options):
            tips, strips = describe(row)
            whole = expand(fs, row, strips)
            for chosen in cuts:
                punctured = remove_caps(whole, chosen)
                k = key(punctured)
                if k in seen:
                    continue
                seen.add(k)
                stats["angular"] += 1
                if not direct_length_test(punctured, all_edges(punctured)):
                    stats["length_rejected"] += 1
                    continue
                stats["positive"] += 1
                yield (
                    punctured,
                    dict(
                        source=name,
                        sites=sites,
                        removed=chosen,
                        cuts=tips,
                        strips=strips,
                        lift_positive=direct_length_test(whole, all_edges(whole)),
                    ),
                )


def ridges(fs):
    """The common edge of two pentagons with a triangle at each end."""
    darts = {(a, b): i for i, (v, w) in enumerate(fs) for a, b in edges(v)}
    for (a, b), i in darts.items():
        j = darts[b, a]
        if a >= b or len(fs[i][0]) != 5 or len(fs[j][0]) != 5:
            continue
        adj = [{k for k, (v, w) in enumerate(fs) if x in v} - {i, j} for x in (a, b)]
        if all(len(z) == 1 and len(fs[next(iter(z))][0]) == 3 for z in adj):
            yield (a, b), i, j


def roof(fs, edge, i, j, mode):
    """Clip both endpoint triangles and fill the four-sided hole."""
    a, b = edge
    r = max(x for v, w in fs for x in v) + 1
    m, n = r + 4, r + 5
    # Boundary of the roof follows b->a on the i side, a->b on j.
    hole = [r, r + 1, r + 2, r + 3]
    near = {(i, a): r + 1, (i, b): r, (j, a): r + 2, (j, b): r + 3}
    darts = {(x, y): k for k, (v, w) in enumerate(fs) for x, y in edges(v)}
    out = []
    for k, (vs, w) in enumerate(fs):
        V = []
        W = []
        for h, x in enumerate(vs):
            if x not in edge:
                V.append(x)
                W.append(w[h])
            elif k in (i, j):
                V.append(near[k, x])
                W.append(5)
            else:
                assert len(vs) == 3
                V.extend(
                    [near[darts[x, vs[h - 1]], x], near[darts[vs[(h + 1) % 3], x], x]]
                )
                W.extend([6, 6])
        out.append((V, W))
    if mode == "square":
        out.extend(([x, y, m], [3] * 3) for x, y in edges(hole))
    else:
        if mode == "transverse":
            hole = hole[1:] + hole[:1]
        x, y, z, w = hole
        out += [
            ([x, y, n, m], [3, 3, 6, 6]),
            ([y, z, n], [3] * 3),
            ([z, w, m, n], [3, 3, 6, 6]),
            ([w, x, m], [3] * 3),
        ]
    return out


def frustum(vs, offset):
    upper = list(range(offset, offset + len(vs)))
    return [
        ([a, b, d, c], [3, 3, 6, 6]) for (a, b), (c, d) in zip(edges(vs), edges(upper))
    ] + [(upper, [len(vs)] * len(vs))]


def isolated_triangles(fs):
    # Replacing one 60-degree sector by two uses 60 degrees of defect.
    angle_sum = Counter()
    for vs, w in fs:
        for v, a in zip(vs, w):
            angle_sum[v] += {3: 60, 5: 108, 6: 120}[a]
    darts = {(a, b): i for i, (v, w) in enumerate(fs) for a, b in edges(v)}
    for i, (vs, w) in enumerate(fs):
        if len(vs) == 3 and all(
            angle_sum[x] < 300 and len(fs[darts[y, x]][0]) == 5 for x, y in edges(vs)
        ):
            yield i


def simple_caps():
    base = list(range(5))
    other = base[::-1]
    top = frustum(base, 5)
    yield top + [(other, [5] * 5)], "pentagon"
    yield top + [([x, y, 10], [3] * 3) for x, y in edges(other)], "pyramid"
    yield top + frustum(other, 10), "second frustum"


def construct():
    stats = Counter()
    found = {}

    def save(fs, group, info):
        if not has_z(fs):
            return
        k = key(fs)
        if k in found:
            return
        assert direct_length_test(fs, all_edges(fs))
        p, u = signature(fs)
        assert p > 0 and p + u < 12
        found[k] = dict(family=group, p=p, u=u, construction=info, faces=fs)

    for fs, info in opened_parents(stats):
        count = len(info["removed"])
        save(fs, f"remove {count}", info)
        for edge, i, j in ridges(fs):
            for mode in ("square", "longitudinal", "transverse"):
                new = roof(fs, edge, i, j, mode)
                if direct_length_test(new, all_edges(new)):
                    save(new, "roof", dict(info, ridge=edge, roof=mode))
        for i in isolated_triangles(fs):
            vs = fs[i][0]
            h = max(t for v, w in fs for t in v) + 1
            save(
                fs[:i] + fs[i + 1 :] + frustum(vs, h),
                "triangle frustum",
                dict(info, triangle=i),
            )
    for fs, mode in simple_caps():
        save(fs, "pentagon frustum", dict(base=mode))
    return list(found.values()), stats


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("strict"))
    cli = parser.parse_args()
    start = time.monotonic()
    fs, stats = construct()
    counts = Counter(x["family"] for x in fs)
    report = dict(
        types=len(fs),
        stats=stats,
        groups=counts,
        seconds=round(time.monotonic() - start, 3),
    )
    print(json.dumps(report, indent=2))
    cli.output.mkdir(parents=True, exist_ok=True)
    (cli.output / "pentagons.jsonl").write_text(
        "".join(json.dumps(o, separators=(",", ":")) + "\n" for o in fs)
    )
    (cli.output / "pentagons.json").write_text(json.dumps(report, indent=2) + "\n")
