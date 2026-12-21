"""Delete packets of walls or enumerate a block without the address index."""

import argparse
import json
from algebra import act, orbit, bit_indices
from atlas import Atlas


def below(block, allowed):
    """Greatest feasible subset, or None if the restricted family is empty."""
    if not 0 <= allowed < 1 << len(block["bits"]):
        raise ValueError("Invalid mask")
    answer = None
    for g in block["gen"]:
        if g & allowed == g:
            answer = (answer or 0) | g
    return answer


def meet(block, s, t):
    """Meet in the labelled block extended by a formal bottom None."""
    if s is None or t is None:
        return None
    return below(block, s & t)


def coarsen(block, walls):
    """Largest mask on this placement using only the specified fine walls."""
    if walls & block["constant"] != block["constant"]:
        return None
    allowed = sum(1 << i for i, p in enumerate(block["bits"]) if p & walls == p)
    return below(block, allowed)


def enumerate_masks(block, quotient=True):
    """Split on the first omitted site, without a visited list or any index."""
    def visit(s, required):
        if not quotient or all(act(s, p) >= s for p in block["group"]):
            yield s
        for i in bit_indices(s & ~required):
            t = below(block, s ^ (1 << i))
            if t is not None and required & t == required:
                yield from visit(t, required)
            required |= 1 << i

    yield from visit((1 << len(block["bits"])) - 1, 0)


def deletions(block):
    """The single-site exclusions, with duplicates merged."""
    top = (1 << len(block["bits"])) - 1
    return sorted({s for i in bit_indices(top) if (s := below(block, top ^ (1 << i))) is not None})


def audit(a):
    count = reps = 0
    for j, b in enumerate(a.blocks, 1):
        q = deletions(b)
        top = (1 << len(b["bits"])) - 1
        assert coarsen(b, b["constant"] | sum(b["bits"])) == top
        for s in q:
            v = top
            for t in q:
                if s != t and s & t == s:
                    v &= t
            assert below(b, v) != s
        for g in b["gen"]:
            v = top
            for t in q:
                if g & t == g:
                    v &= t
            assert v == g
        count += len(q)
        reps += len({min(orbit(s, b["group"])) for s in q})
        if len(b["bits"]) <= 8:
            assert sorted(enumerate_masks(b)) == a.masks(j, 0)
    print(count, "distinct proper exclusions,", reps, "up to symmetry")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    p = parser.add_subparsers(dest="cmd", required=True)
    p.add_parser("check")
    for name, args in [("below", ["block", "allowed"]), ("forbid", ["block", "forbidden"]),
                       ("coarsen", ["block", "walls"]), ("list", ["block"])]:
        cmd = p.add_parser(name)
        for key in args:
            cmd.add_argument(key, type=lambda s: int(s, 0))
    r = parser.parse_args()
    a = Atlas()
    if r.cmd == "check":
        return audit(a)
    b = a.block(r.block)
    if r.cmd == "list":
        for m in enumerate_masks(b):
            print(m)
        return
    if r.cmd == "coarsen":
        m = coarsen(b, r.walls)
    else:
        allowed = r.allowed if r.cmd == "below" else ((1 << len(b["bits"])) - 1) ^ r.forbidden
        m = below(b, allowed)
    print(json.dumps(None if m is None else {"selection": m, "id": a.identify(r.block, m)}))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
