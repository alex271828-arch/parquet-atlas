"""Fresh equilibrium calculation and union basis for arbitrary site packets."""

from cap import *
from generate import largest, project, rays, minimal


def family(f, rows, labels):
    # First compute supports at the level of individual wall variables.
    old = {i for i, k in enumerate(labels) if k < 0}
    allcols = set(range(len(labels)))
    free = largest(f, rows, old)
    rest = allcols - free
    proj = project(f, rows, free)
    ex = rays(f, proj, rest)
    prim = {i: [] for i in rest}
    tag = defaultdict(set)
    for i in rest:
        tag[labels[i]].add(i)
    for s in ex:
        used = mask(labels[i] for i in bit_indices(s) if labels[i] >= 0)
        for i in bit_indices(s):
            prim[i].append(used)
    # To force a packet, require one covering support for EACH of its wall variables.
    opt = {i: minimal(S) for i, S in prim.items()}

    def forced(init):
        todo = [init]
        seen = {init}
        result = []
        while todo:
            m = todo.pop()
            if any(x & m == x for x in result):
                continue
            bad = None
            for k in [-1, *bit_indices(m)]:
                for i in tag[k]:
                    if not any(x & m == x for x in opt[i]):
                        bad = i
                        break
                if bad != None:
                    break
            if bad is None:
                result.append(m)
            else:
                for z in opt[bad]:
                    if m | z not in seen:
                        seen.add(m | z)
                        todo.append(m | z)
        return minimal(result)

    gens = set(forced(0))
    for i in set(labels) - {-1}:
        gens.update(forced(1 << i))
    return delete_redundant(gens)
