"""List bare plane trees on at most twelve sites, up to a global reflection.

Each vertex carries a cyclic order of its incident edges. An isomorphism
preserves all these orders or reverses all of them simultaneously. Signatures
in the optional listing use balanced parentheses for an ordered planted tree.
"""
import argparse
from functools import cache
from math import comb


@cache
def planted(n):
    """Children in order after the distinguished parent edge."""
    if n == 1:
        return ((),)
    return tuple((first,) + siblings
                 for m in range(1, n)
                 for first in planted(m)
                 for siblings in planted(n - m))


@cache
def height(tree):
    return 1 + max((height(branch) for branch in tree), default=0)


@cache
def mirror(tree):
    return tuple(mirror(branch) for branch in reversed(tree))


def rotations(branches):
    return [branches[i:] + branches[:i] for i in range(len(branches))] or [()]


def enumerate_trees(n):
    oriented = set()
    for branches in planted(n):
        # A sole central vertex has two deepest branches of equal height.
        levels = [height(branch) for branch in branches]
        if levels and levels.count(max(levels)) < 2:
            continue
        oriented.add(("V", min(rotations(branches))))
    for m in range(1, n // 2 + 1):
        for a in planted(m):
            for b in planted(n - m):
                # An edge joins the two centers precisely when its two
                # planted halves have equal height.
                if height(a) == height(b):
                    oriented.add(("E", tuple(sorted((a, b)))))

    result = set()
    rooted_count = 0
    for kind, arms in oriented:
        if kind == "E":
            reflected = tuple(sorted(mirror(part) for part in arms))
            symmetry_order = 1 + (arms[0] == arms[1])
        else:
            reflected = min(rotations(mirror(arms)))
            symmetry_order = rotations(arms).count(arms)
        assert (kind, reflected) in oriented
        result.add((kind, min(arms, reflected)))
        # Marking a corner kills every orientation-preserving automorphism.
        corners = max(1, 2 * (n - 1))
        assert corners % symmetry_order == 0
        rooted_count += corners // symmetry_order
    catalan = comb(2 * n - 2, n - 1) // n
    assert rooted_count == len(planted(n)) == catalan
    return result, len(oriented), rooted_count


def encode(tree):
    return "(" + "".join(encode(child) for child in tree) + ")"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-sites", type=int, choices=range(1, 13), default=12)
    parser.add_argument("--list", action="store_true", help="print one centered signature per tree")
    args = parser.parse_args()
    total = total_oriented = total_rooted = 0
    print("sites   up_to_mirror   oriented   corner_rooted")
    for n in range(1, args.max_sites + 1):
        trees, oriented, rooted = enumerate_trees(n)
        if n <= 6:
            assert len(trees) == (1, 1, 1, 2, 3, 6)[n - 1]
        print(f"{n:5}   {len(trees):12}   {oriented:8}   {rooted:13}")
        if args.list:
            for kind, arms in sorted(trees):
                print(kind + encode(arms))
        total += len(trees)
        total_oriented += oriented
        total_rooted += rooted
    print(f"total   {total:12}   {total_oriented:8}   {total_rooted:13}")
