"""Verify a signed-root description of the Atlas's fixed-core opening rules.

Run python3 research/parquet_atlas_opening_blocks.py [--show] from any directory.
Only Python 3.10+ and the distributed explorer and Atlas CSVs are needed.

The input is the labelled opening test on each ordinary core (families
2 through 11 and 13). Histograms count the already tabulated stabilizer
orbits. This checks their totals against the core table, without redoing
orbit enumeration, geometric feasibility, or metric elimination.

A mask hits each positive clause and hits both sides or neither side of
every signed pair. After propagation, independently reconstruct a directed
multigraph or pentagonal configuration for each connected set of remaining
signed pairs. Require exact equality of all signed cuts or line tests.
An unconstrained balance coordinate is a zero column, even if it appears
in a positive clause. Different blocks may share a positive clause.

With --show, row indices are one-based in the corresponding distributed
data file. Site indices are zero-based bit positions. An A block lists the
ordered endpoints of each arc. H2 entries are angles in units of 36 degrees.

Why the tests suffice
---------------------
In a graph the two sides of every cut are hit together precisely when
every selected arc belongs to a selected directed cycle. Otherwise the
vertices reachable from the head of a bad arc give a one-way cut. Adding
cycle flows produces a nonnegative circulation of exactly that support.
For the planar block, a set of nonzero vectors admits a dependence with
all coefficients positive iff no line through zero puts them in a closed
half-plane with at least one vector in its interior (separation in their
span). A separating boundary can be rotated to touch a selected vector,
so the five line tests suffice. The empty set gives the zero flow.

The labelled support poset is ordered by inclusion. Unions preserve the
input tests, so they are joins and a greatest element exists. An ideal
poset of a PIP (poset with inconsistent pairs) with a greatest element
cannot have conflicts: each principal ideal is consistent, so the top
ideal contains all elements. It is then a distributive lattice with a
least element. We certify a Boolean poset, absence of a least element,
or a failure of distributivity at every core. Every Boolean poset is
the ideal poset of an antichain with no conflicts.
"""
import argparse
import csv
import json
from collections import Counter, defaultdict
from itertools import permutations, product
from pathlib import Path

OUTPUT = Path(__file__).resolve().parents[1] / "output"
DIST = OUTPUT / "dodecahedral-explorer" / "dist"


def data(name):
    text = (DIST / f"{name}-data.js").read_text(encoding="utf-8")
    return json.JSONDecoder().raw_decode(text.split("=", 1)[1].lstrip())[0]


def table(folder):
    with (OUTPUT / folder / "ordinary-cores.csv").open(newline="") as f:
        yield from csv.DictReader(f)


def bits(mask):
    return [i for i in range(mask.bit_length()) if mask & (1 << i)]


def canonical(pairs):
    """Signed rows are defined up to reversal."""
    return sorted(tuple(sorted(row)) for row in pairs)


def cuts(arcs, n):
    """All cuts, keeping the last vertex on the far side."""
    rows = []
    for side in range(1, 1 << (n - 1)):
        out = into = 0
        for i, (a, b) in arcs.items():
            if (side >> a & 1) > (side >> b & 1):
                out |= 1 << i
            if (side >> a & 1) < (side >> b & 1):
                into |= 1 << i
        rows.append((out, into))
    return canonical(rows)


def valid(mask, hits, pairs):
    return (all(mask & a for a in hits)
            and all(bool(mask & a) == bool(mask & b) for a, b in pairs))


def indexed(family, row, available, hist, hits, pairs):
    assert len(hist) == available.bit_count() + 1 and hist[-1] == 1
    assert hist[0] == int(valid(0, hits, pairs))
    return family, row, available, sum(hist), hits, pairs


def cores():
    rot = data("rot")["rows"]
    for family, records in [(2, rot), (4, data("br"))]:
        for i, rec in enumerate(records, 1):
            if family == 2:
                _, _, available, tests, _, hist = rec
            else:
                parent, _, tests, hist, _ = rec
                available = rot[parent][2]
            # In the two rotunda indices -1 is an unconditional hit.
            hits, pairs = [], []
            for a, b in tests:
                if a == -1:
                    hits.append(b)
                else:
                    pairs.append((a, b))
            yield indexed(family, i, available, hist, hits, pairs)

    ico = data("ico")
    edge = {e: 1 << i for i, e in enumerate(ico["edges"])}
    contacts = {}
    for i, core in enumerate(ico["cores"], 1):
        available = sum(edge[e] for e in core["contacts"])
        contacts[core["cut"]] = available
        pairs = []
        if core["rule"] == "balance":
            pairs = [tuple(sum(edge[e] for e in core[s]) for s in ("P", "N"))]
        elif core["rule"] == "cycles":
            arcs = {j: tuple(core["arcs"][e]) for j, e in enumerate(ico["edges"])}
            assert set(arcs.values()) == set(permutations(range(6), 2))
            pairs = cuts(arcs, 6)
        else:
            assert core["rule"] == "free"
        yield indexed(3, i, available, core["by_openings"], [], pairs)

    for i, (cut, _, a, b, _, hist, *_) in enumerate(data("bi")["rows"], 1):
        hits = [a] if a and not b else []
        pairs = [(a, b)] if b else []
        yield indexed(5, i, contacts[cut], hist, hits, pairs)

    for family, name in [(6, "wheel"), (7, "diamond"), (8, "one"),
                         (10, "paths"), (11, "triangles")]:
        for i, form in enumerate(data(name), 1):
            for j, core in enumerate(form["cores"], 1):
                available = sum(1 << k for k, (a, b) in enumerate(form["edges"])
                                if not core["tips"] & ((1 << a) | (1 << b)))
                hits, pairs = core["positive"], core["pairs"]
                masks = core["masks"]
                assert all(not m & ~available and valid(m, hits, pairs) for m in masks)
                assert (0 in masks) == valid(0, hits, pairs)
                assert (available in masks) == valid(available, hits, pairs)
                yield family, (i, j), available, len(masks), hits, pairs

    for rec in table("parquet-atlas-remainder"):
        if rec["group"] in ("Empty", "Cycles", "Prism or antiprism"):
            assert rec["original_contacts"] == "0" and rec["types"] == "1"
            family = 9 if rec["group"] == "Empty" else 13
            yield family, rec["core"], 0, 1, [], []


def simplify(hits, pairs):
    """A required subset on one side forces a hit on the other side."""
    required = set(hits)
    while True:
        old = len(required)
        for a, b in pairs:
            if any(c & a == c for c in required):
                required.add(b)
            if any(c & b == c for c in required):
                required.add(a)
        if len(required) == old:
            break
    assert 0 not in required
    hits = sorted(a for a in required if not any(b != a and b & a == b for b in required))
    pairs = [(a, b) for a, b in pairs
             if not any(c & a == c or c & b == c for c in hits)]
    return hits, pairs


def blocks(pairs):
    """Components of the incidence graph of signed rows and contact sites."""
    left = [{i: 1 if a >> i & 1 else -1 for i in bits(a | b)} for a, b in pairs]
    while left:
        rows = [left.pop()]
        for row in rows:
            for other in left.copy():
                if row.keys() & other.keys():
                    rows.append(other)
                    left.remove(other)
        columns = {i: tuple(row.get(i, 0) for row in rows)
                   for i in sorted(set().union(*rows))}
        lines = defaultdict(list)
        for i, v in columns.items():
            lines[tuple(map(abs, v))].append(i)
        tests = canonical((sum(1 << i for i in row if row[i] == 1),
                           sum(1 << i for i in row if row[i] == -1)) for row in rows)
        yield columns, lines, tests


def graphic(columns, lines, tests):
    """Recognize singleton cuts, recover incidence columns and retest all cuts."""
    n = {1: 2, 3: 3, 7: 4, 15: 5, 31: 6}[len(tests)]
    assert len(lines) == n * (n - 1) // 2
    stars = [j for j in range(len(tests)) if sum(v[j] for v in lines) == n - 1]
    if n == 2:
        stars *= 2
    assert len(stars) == n
    for signs in product((1, -1), repeat=n - 1):
        cols = {i: [s * v[j] for s, j in zip((1,) + signs, stars)]
                for i, v in columns.items()}
        if all(v.count(1) == v.count(-1) == 1 for v in cols.values()):
            arcs = {i: (v.index(1), v.index(-1)) for i, v in cols.items()}
            if cuts(arcs, n) == tests:
                return f"A{n-1}", arcs
    raise AssertionError(tests)


def pentagonal(columns, lines, tests):
    """Find an inscribed regular pentagon among the signed directions."""
    assert len(lines) == 5
    for reps in product(*lines.values()):
        for tail in permutations(reps[1:]):
            order = (reps[0],) + tail
            angles = {}
            for k, r in enumerate(order):
                for i in lines[tuple(map(abs, columns[r]))]:
                    angles[i] = (2 * k + 5 * (columns[i] != columns[r])) % 10
            # Determine the sign of each determinant by its angular interval.
            signs = canonical((sum(1 << i for i, x in angles.items() if 1 <= (x-z) % 10 <= 4),
                               sum(1 << i for i, x in angles.items() if 6 <= (x-z) % 10 <= 9))
                              for z in range(0, 10, 2))
            if signs != tests:
                continue
            # In star order the five cyclic triples are exactly the minimal
            # nonempty supports. No directed graph on those five arcs works.
            # Indeed abc and eab must be directed triangles sharing the
            # two-arc path a,b (or b,a). Thus c and e would be parallel
            # and point the same way, impossible in the triangle cde.
            # The empty support rules out any additional mandatory hit.
            star = [order[(2 * k) % 5] for k in range(5)]
            triples = {sum(1 << star[(j+k) % 5] for k in range(3)) for j in range(5)}
            for m in range(32):
                mask = sum(1 << star[i] for i in bits(m))
                assert valid(mask, [], tests) == (not mask or any(mask & t == t for t in triples))
            # The five atoms in this interval violate join-primality.
            assert covered_atom(triples)
            return "H2", angles
    raise AssertionError(tests)


def covered_atom(atoms):
    """A distributive lattice cannot have an atom below the join of others.

    Distributing meet with that atom would give a join of bottom elements.
    """
    for a in atoms:
        union = 0
        for b in atoms:
            if a != b:
                union |= b
        if a & union == a:
            return True
    return False


def cycles(arcs):
    """The atoms of a graph block are its simple directed cycles."""
    choices = defaultdict(list)
    for site, edge in arcs.items():
        choices[edge].append(1 << site)
    n = 1 + max(max(e) for e in choices)
    for length in range(2, n + 1):
        for p in permutations(range(n), length):
            if p[0] == min(p):
                edges = [(p[i-1], p[i]) for i in range(length)]
                for selected in product(*(choices[e] for e in edges)):
                    yield sum(selected)


def greatest_below(mask, hits, pairs):
    """Delete what cannot occur in a valid subset. None means no such subset.

    If one side is absent in the upper bound, the opposite side must be
    absent in every feasible subset. After propagation only mandatory
    hits can fail, and their failure persists in every smaller mask.
    """
    while True:
        previous = mask
        for a, b in pairs:
            if not mask & a:
                mask &= ~b
            if not mask & b:
                mask &= ~a
        if mask == previous:
            return mask if valid(mask, hits, pairs) else None


def poset(available, hits, pairs, result):
    top = greatest_below(available, hits, pairs)
    assert top is not None
    if hits:
        # The intersection is the only possible least element.
        forced = sum(1 << i for i in bits(top)
                     if greatest_below(top ^ (1 << i), hits, pairs) is None)
        if not valid(forced, hits, pairs):
            return "no least element"
        assert not pairs and all(a.bit_count() == 1 for a in hits)
        return "Boolean, forced open"
    if not pairs:
        return "Boolean, free"
    if top != available:
        assert canonical(pairs) == [(0, 1), (0, 2)]
        return "Boolean, forced closed"
    if any(name == "H2" for name, _ in result):
        # The five-site interval was verified by pentagonal().
        return "nondistributive"
    for _, arcs in result:
        atoms = set(cycles(arcs))
        if covered_atom(atoms):
            return "nondistributive"
        # All remaining active blocks have just one cycle, on all sites.
        assert len(arcs) in (2, 3) and atoms == {sum(1 << i for i in arcs)}
    return "Boolean, simultaneous openings"


def main(show):
    counts, rules, signatures, exceptions = Counter(), Counter(), Counter(), []
    posets, weights = Counter(), Counter()
    for family, row, available, total, hits, pairs in cores():
        counts[family, total] += 1
        assert all(a > 0 and not a & ~available for a in hits)
        assert all(a >= 0 and b >= 0 and not a & b and a | b
                   and not (a | b) & ~available for a, b in pairs)
        reduced, balanced = simplify(hits, pairs)
        rules[bool(reduced), bool(balanced)] += 1
        result = [(pentagonal if len(tests) == 5 else graphic)(cols, lines, tests)
                  for cols, lines, tests in blocks(balanced)]
        signature = tuple(sorted(name for name, _ in result))
        signatures[signature] += 1
        if "H2" in signature:
            assert not hits and not reduced
            exceptions.append((family, row, total))
        kind = poset(available, reduced, balanced, result)
        posets[kind] += 1
        weights[kind] += total
        if show:
            print(family, row, "sites", bits(available), "hits", list(map(bits, reduced)),
                  result, kind)

    expected = Counter((int(r["number"]), int(r["types"]))
                       for r in table("parquet-atlas-tables"))
    assert counts == expected
    n, types = counts.total(), sum(t * k for (_, t), k in counts.items())
    exceptional = sum(t for _, _, t in exceptions)
    assert (n, types, len(exceptions), exceptional) == (7322, 30354258, 16, 1350)
    assert rules == {(False, False): 6465, (True, False): 426,
                     (False, True): 399, (True, True): 32}
    assert posets == {"Boolean, free": 6465, "Boolean, forced open": 75,
                      "Boolean, forced closed": 18, "Boolean, simultaneous openings": 65,
                      "no least element": 383, "nondistributive": 316}
    print("Ordinary cores and types", n, types)
    print("Graphical with possible hit clauses", n - len(exceptions), types - exceptional)
    print("Pentagonal exceptions", len(exceptions), exceptional)
    print("Cores by (positive clauses, signed pairs)", dict(rules))
    print("Cores by balance blocks", dict(sorted(signatures.items())))
    print("Labelled inclusion poset, cores, tabulated orbit types")
    for kind in sorted(posets):
        print(kind, posets[kind], weights[kind])
    print("Exceptions (family, data row, types)")
    for entry in exceptions:
        print(*entry)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--show", action="store_true", help="print each core's reconstruction")
    main(parser.parse_args().show)
