"""Construct the empty contact-graph chapter using the recorded pass-B reductions.

export FILE stores an independent, replayable construction book.  The replay
and show commands can then read that file without consulting the census.
verify additionally checks all canonical face maps against the archived census.
"""
import argparse
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
import json
from pathlib import Path

from parquet_pass_b_genetics import OUT, SOURCES, darts, pack, read_gz, replay
from parquet_sixty_trivalent_sweep import fingerprint


NAMED = {
    "tetrahedron": "b96e5b071cae6649c29e6f666a7038737e6c723114a39c33748c6e4733db0421",
    "acute rhombohedron": "fbc283931cd0a8f965c257ef704d8ad0b301344ecafd2b0629f4456f02b068c3",
    "truncated cube": "f2300f7278774df61d516c1b34f9a8d7709c623a2bd1de5079197d95c2c97f01",
    "triangular prism": "00f2102cd7106ec9dcb62c5d6a924916d9c84de453e1099cc6faa2edd68e6ec6",
}


def empty_targets():
    classes = json.loads((OUT / "contact-atlas.json").read_bytes())["classes"]
    empty, = (group for group in classes if group["sites"] == 0)
    return set(empty["cores"])


def reductions():
    founders = {}
    parents = defaultdict(dict)
    for name in SOURCES:
        doc = json.loads((OUT / (name + ".json")).read_bytes())
        for record in doc["roots"]:
            key, code = record["key"], darts(record["darts"])
            assert founders.setdefault(key, code) == code and fingerprint(code) == key
        for child, record in doc["parent_of"].items():
            rule = dict(record)
            parent = rule.pop("parent")
            rule.setdefault("move", "clip")
            parents[child].setdefault(parent, rule)
    doc = json.loads((OUT / "ridge-core-arrows.json").read_bytes())
    for child, alternatives in doc["child_to_parent"].items():
        for parent, rule in alternatives.items():
            parents[child].setdefault(parent, rule)
    return founders, parents


def minimum_cover(rows):
    """Cover target -> possible founders, and certify optimality by disjoint rows."""
    unique = {min(options) for options in rows.values() if len(options) == 1}
    unresolved = tuple(sorted(k for k, options in rows.items() if options.isdisjoint(unique)))

    @cache
    def cover(keys):
        if not keys:
            return ()
        row = min((rows[k] for k in keys), key=lambda s: (len(s), sorted(s)))
        options = []
        for base in sorted(row):
            left = tuple(k for k in keys if base not in rows[k])
            options.append(tuple(sorted((base,) + cover(left))))
        return min(options, key=lambda s: (len(s), s))

    extra = cover(unresolved)
    # Any cover needs one different founder per pairwise disjoint row.  The
    # witness here has exactly as many rows as the feasible additional cover.
    for keys in combinations(unresolved, len(extra)):
        if all(rows[x].isdisjoint(rows[y]) for x, y in combinations(keys, 2)):
            return unique | set(extra), {
                "forced": len(unique),
                "targets_requiring_additional_founders": len(unresolved),
                "additional_founders": list(extra),
                "disjoint_founder_options": {k: sorted(rows[k]) for k in keys},
            }
    raise ValueError("No disjoint-row certificate for the computed minimum")


def build(targets=None, *, cover_solver=minimum_cover):
    founders, parents = reductions()

    @cache
    def terminal_choices(key):
        if key not in parents:
            assert key in founders
            return frozenset([key])
        return frozenset().union(*(terminal_choices(p) for p in parents[key]))

    rows = {key: terminal_choices(key) for key in sorted(empty_targets() if targets is None else targets)}
    bases, certificate = cover_solver(rows)
    coverage = Counter(p for options in rows.values() for p in options)
    order = sorted(bases, key=lambda p: (-coverage[p], p))
    rank = {p: i for i, p in enumerate(order)}

    @cache
    def address(key):
        if key not in parents:
            return rank.get(key, len(rank)), 0, None
        return min((address(p)[0], address(p)[1] + 1, p) for p in parents[key])

    steps = {}
    for key in rows:
        assert address(key)[0] < len(rank)
        while key not in bases and key not in steps:
            parent = address(key)[2]
            steps[key] = dict(parent=parent, **parents[key][parent])
            key = parent
    named = set(NAMED.values())
    return {
        "format": "1",
        "scope": "Unmarked empty contact-graph ordinary cores of pass B outside the decorated dodecahedra.",
        "founders": {p: founders[p] for p in order},
        "steps": dict(sorted(steps.items())),
        "targets": sorted(rows),
        "cover_certificate": certificate,
        "named_coverage": {name: coverage[p] for name, p in NAMED.items()},
        "distinct_targets_from_named_founders": sum(not options.isdisjoint(named) for options in rows.values()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    export = commands.add_parser("export")
    export.add_argument("file", type=Path, help="destination gzipped JSON construction book")
    for name in ("replay", "verify", "show"):
        command = commands.add_parser(name)
        command.add_argument("--book", type=Path, help="read an exported book instead of building it")
        if name == "show":
            command.add_argument("prefix", help="unique prefix of a target's canonical identifier")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    book = read_gz(args.book) if getattr(args, "book", None) else build()
    if args.action == "show":
        hits = [key for key in book["targets"] if key.startswith(args.prefix)]
        if len(hits) != 1:
            parser.error(f"Give a unique target prefix ({len(hits)} matches)")
        key, = hits
        path = []
        while key not in book["founders"]:
            rule = book["steps"][key]
            path.append(dict(result=key, **rule))
            key = rule["parent"]
        print(json.dumps(dict(founder=key, darts=book["founders"][key], steps=path[::-1]), indent=2))
        return
    maps, traces = replay(book)
    if args.action == "verify":
        assert maps.keys() == empty_targets()
        data = read_gz(OUT / "residual-core-codes.json.gz")
        assert all(code == darts(data[key]) for key, code in maps.items())
        print(f"Verified all {len(maps):,} full angle-labelled maps against the census.")
    if args.action == "export":
        pack(args.file, book)
    summary = {
        "targets": len(maps),
        "founders": len(book["founders"]),
        "steps_in_forest": len(book["steps"]),
        "maximum_steps_to_a_target": max(traces[k][1] for k in maps),
        "forced_founders": book["cover_certificate"]["forced"],
        "additional_founders": len(book["cover_certificate"]["additional_founders"]),
        "named_coverage": book["named_coverage"],
        "distinct_targets_from_named_founders": book["distinct_targets_from_named_founders"],
    }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
