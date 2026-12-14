"""Post hoc comparison with the old B census. Omit this for independent proofs."""

from recipes import *
from h_coarse.erase import branch
from from_z import base
from multiprocessing import get_context


def run(d):
    def read(group, filename):
        return load_maps(d / group / (filename + ".json.gz"))

    pre = read("two", "contributing-bases")
    rest = read("other", "contributing-bases")
    old = {c for c in load_maps(OUT / "bases.json.gz") if max(x[0] for x in c) <= 6 and branch(c)}
    assert not pre & rest and pre | rest == old
    primary = read("two", "certified")
    other = read("other", "certified")
    assert primary.isdisjoint(other)
    small = sorted(load_maps(OUT / "small/certified.json.gz"))
    with get_context("fork").Pool(5) as pool:
        parents = dict(zip(small, pool.imap(base, small, chunksize=12)))
    assert {c for c, b in parents.items() if b in pre} == primary
    assert {c for c, b in parents.items() if b in rest} == other
    assert read(".", "certified") <= primary
    w = json.loads(gzip.decompress((OUT / "h-coarse/witnesses.json.gz").read_bytes()))
    op = {
        r["base"]: "direct"
        for r in w
        if any(q["in_Z"] and q["keep_P"] for q in r["direct"]["parents"])
    }
    for row in json.loads(gzip.decompress((OUT / "h-exchange/witnesses.json.gz").read_bytes())):
        assert row["base"] not in op
        op[row["base"]] = row["proposal"]["method"]
    groups = {}
    for b in old:
        k = op[fingerprint(b)]
        groups.setdefault(branch(b), Counter())[k] += 1
    rec = json.loads((DEST / "edits.json").read_bytes())
    assignment = {r["check"]: r["parent"] for r in rec}
    assert len(assignment) == len(rest)
    ls = Counter(assignment[fingerprint(parents[c])] for c in other)
    seeds = {fingerprint(m): m for m in z_source()}
    hist = Counter(assignment.values())
    ledger = [[n, sig(seeds[n]), hist[n], ls[n]] for n in sorted(hist)]
    summary(
        d / "comparison.json",
        dict(
            known_small_BH=len(old),
            known_cores=len(primary | other),
            cases=groups,
            other_seeds=ledger,
            full_code_equality=True,
        ),
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]) if len(sys.argv) > 1 else OUT / "mirrors")
