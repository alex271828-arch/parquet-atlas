"""A minimum cover by contraction parents for the recorded d >= 3 maps.
This structural audit cannot establish completeness of its input.
"""
import argparse
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from reduce_maps import edges, key, reductions, signature, zero_sets
from compare import ARCHIVE, audit
from tripod import run as tripod


def rank(faces):
    return (len({x for v, _ in faces for x in v}), len(faces), signature(faces), key(faces))


def write_rows(path, rows):
    with path.open("w") as stream:
        for row in rows:
            print(json.dumps(row, separators=(",", ":")), file=stream)


def run(source, out):
    maps, ids, deficit, witnesses = {}, {}, {}, {}
    with gzip.open(source, "rt") as stream:
        for ref, obj in sorted(json.load(stream)["types"].items()):
            fs = obj["faces"]
            p, u, r = audit(fs)
            if r and p+u <= 9:
                k = key(fs)
                assert k not in ids
                ids[k], maps[k], deficit[k] = ref, fs, 12-p-u
    y = tripod()
    assert key(y["faces"]) in ids
    out.mkdir(parents=True, exist_ok=True)
    (out / "tripod.json").write_text(json.dumps(y, indent=2) + "\n")

    # Include all parents, even those without R or Z.
    queue = list(maps)
    for k in queue:
        witnesses[k] = {k: []}
        for j, fs, zero in reductions(maps[k]):
            if j not in maps:
                queue.append(j)
                maps[j] = fs
            witnesses[k][j] = zero
    for k, w in witnesses.items():
        for j in w:
            assert witnesses[j].keys() <= w.keys()
            if k != j:
                assert rank(maps[j])[0] < rank(maps[k])[0]

    terminals = {k for k in maps if len(witnesses[k]) == 1}
    choices = {k: terminals & witnesses[k].keys() for k in ids}
    assert all(choices.values())
    assert set.union(*choices.values()) == terminals
    order = sorted(terminals, key=lambda k: rank(maps[k]))
    number = {k: i for i, k in enumerate(order, 1)}
    mandatory, lower = set(), []
    for k, options in choices.items():
        if len(options) == 1 and options.isdisjoint(mandatory):
            mandatory.update(options)
            lower.append(k)
    missing = [k for k, opts in choices.items() if opts.isdisjoint(mandatory)]
    # Lower bound by disjoint sets of terminals. Check that choosing
    # just one from each of these sets covers every row.
    taken, used = set(mandatory), set(mandatory)
    for k in sorted(missing, key=lambda k: (len(choices[k]), k)):
        if choices[k].isdisjoint(used):
            lower.append(k)
            taken.add(min(choices[k], key=number.get))
            used.update(choices[k])
    assert len(set.union(*(choices[k] for k in lower))) == sum(len(choices[k]) for k in lower)
    assert all(taken & opts for opts in choices.values()) and len(taken) == len(lower)
    root = {k: min(taken & opts, key=number.get) for k, opts in choices.items()}
    family = Counter(root.values())
    assert family.keys() == taken

    def obstruction(fs):
        # For a terminal target distinguish the first reason all trials fail.
        result = "no_nonconstant_bits"
        for zero in zero_sets(fs):
            area = sum(sum(e not in zero for e in edges(v)) >= 3 for v, _ in fs)
            if area >= 4:
                return "quotient_or_lengths"
            result = "too_few_area_faces"
        return result

    blocked = {k: obstruction(maps[k]) for k in terminals & ids.keys()}
    by_d, groups = defaultdict(Counter), Counter()
    for k in ids:
        c = by_d[deficit[k]]
        c["targets"] += 1
        c["irreducible"] += k in terminals
        c["reducible"] += k not in terminals
        parents = [signature(maps[j]) for j in witnesses[k] if k != j]
        c["without_Z"] += any("Z" not in s for s in parents)
        c["without_R"] += any("R" not in s for s in parents)
        c["same_p"] += any(s.count("P") == signature(maps[k]).count("P") for s in parents)
    for j in order:
        sig = signature(maps[j])
        group = "".join(t for t in "RZ" if t in sig) or "neither"
        groups[group, "all"] += 1
        groups[group, "chosen"] += j in taken
        groups[group, "assigned"] += family[j]

    write_rows(out / "roots.jsonl", (
        dict(root=number[k], faces=maps[k], signature=signature(maps[k]),
             chosen=k in taken, mandatory=k in mandatory, assigned=family[k],
             catalogue_id=ids.get(k), obstruction=blocked.get(k))
        for k in order))
    write_rows(out / "assignments.jsonl", (
        dict(id=ids[k], d=deficit[k], assigned=number[root[k]],
             lower_bound_witness=k in lower,
             alternatives=[dict(root=number[j], zero=witnesses[k][j])
                           for j in sorted(choices[k], key=number.get)])
        for k in sorted(ids, key=lambda k: (number[root[k]], ids[k]))))
    report = dict(
        scope="Contractions of recorded maps with R, Z, d >= 3. No independent exhaustion.",
        counts=dict(sorted(by_d.items())), totals=dict(sum(by_d.values(), Counter())),
        maps_with_intermediates=len(maps), terminals=len(order),
        terminal_targets=dict(sorted(Counter(blocked.values()).items())),
        terminal_options=dict(sorted(Counter(map(len, choices.values())).items())),
        mandatory=len(mandatory), left_after_mandatory=len(missing),
        minimum_roots=len(taken), disjoint_witnesses=len(lower),
        by_terminal_faces={a: {b: groups[a, b] for b in ("all", "chosen", "assigned")}
                           for a in ("RZ", "Z", "R", "neither")},
        tripod=ids[key(y["faces"])])
    (out / "summary.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parents[4]
                        / "output/z-universal/strict/reductions")
    args = parser.parse_args()
    run(args.archive, args.output)
