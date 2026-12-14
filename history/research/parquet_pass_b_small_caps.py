"""Recognize and generate equiangular-base cap attachments in the remaining 807 cores."""
from collections import Counter, defaultdict
from functools import cache
from itertools import product
import json

import sympy as sp
import z3

from parquet_pass_b_cap_parents import grow, matches, polygons
from parquet_pass_b_empty_box_corners import NORMALS, assignments, dot, initial_domains, obligations
from parquet_pass_b_empty_constructions import OUT, darts, empty_targets, read_gz
from parquet_pass_b_empty_decagons import exterior
from parquet_rim10_search_topology import map_code
from parquet_sixty_q27_core_geometry import CoreTopology

MOVES = (("pyramid", 4), ("pyramid", 5), ("frustum", 4), ("frustum", 5),
         ("cupola", 6), ("cutcupola", 6), ("prism", 6))
B = [3, 6, 6, 6, 6]


def diminish(t, removed, rim):
    cells = [cell for j, cell in enumerate(polygons(t)) if j not in removed]
    if len(cells) < 3:
        return None
    return flat_map(cells, rim)


def flat_map(cells, rim):
    try:
        c = map_code([*cells, (rim, [len(rim)]*len(rim))], None)
        t = CoreTopology(c)
    except (KeyError, ValueError):
        return None
    if any(len({t.fid[t.twin[d]] for d in f}) != len(f) for f in t.faces):
        return None
    if any(len({t.vid[t.twin[d]] for d in s}) != len(s) for s in t.stars):
        return None
    return c


def parents(code):
    t = CoreTopology(code)
    out = set()
    for kind, n in (("pyramid", 4), ("pyramid", 5), ("cupola", 3)):
        for inside, rim in matches(t, kind, n):
            out.add(diminish(t, inside, rim))
    for f in t.faces:
        k = len(f)
        if k not in (4, 5, 6) or any(t.label[d] != k for d in f):
            continue
        top_angles = []
        for d in f:
            e = t.twin[d]
            side = t.faces[t.fid[e]]
            if len(side) != 4:
                break
            w = tuple(t.label[q] for q in side)
            if w == (4,)*4:
                top_angles.append(4)
            elif sorted(w) == [3, 3, 6, 6] and t.label[e] == t.label[t.follow[e]] == 6:
                top_angles.append(6)
            else:
                break
        else:
            side_set = {t.fid[t.twin[d]] for d in f}
            if len(side_set) != k:
                continue
            if k in (4, 5) and set(top_angles) != {6}:
                continue
            if k == 6 and top_angles not in ([4]*6, [4, 6]*3, [6, 4]*3):
                continue
            try:
                cells, rim = exterior(t, f)
            except (AssertionError, KeyError):
                continue
            if len(rim) == k and len(cells) >= 3:
                out.add(flat_map(cells, rim))
    return out - {None}


def attach(code, t, face, kind, k, shift):
    if kind in ("cupola", "pyramid"):
        return grow(code, dict(face=face, cap=kind, k=3 if kind == "cupola" else k,
                               offset=shift, direction=1))
    cells = polygons(t)
    lower = cells.pop(face)[0]
    start = max(t.vid.values()) + 1
    upper = tuple(range(start, start+k))
    cells.append((upper, (k,)*k))
    for i in range(k):
        j = (i+1) % k
        rectangle = kind == "prism" or (kind == "cutcupola" and i % 2 != shift)
        w = (4,)*4 if rectangle else (3, 3, 6, 6)
        cells.append(((lower[i], lower[j], upper[j], upper[i]), w))
    return map_code(cells, None)


@cache
def fold(a, b, c):
    alpha, beta, gamma = [(1-sp.Rational(2, n))*sp.pi for n in (a, b, c)]
    return (sp.cos(gamma)-sp.cos(alpha)*sp.cos(beta))/(sp.sin(alpha)*sp.sin(beta))


@cache
def strictly_convex_pair(end, cap):
    expression = sp.simplify(fold(*end) + fold(*cap))
    assert expression.is_positive is not None, expression
    return bool(expression.is_positive)


def trivalent_ends(t):
    ends = defaultdict(list)
    for s in t.stars:
        if len(s) == 3:
            for i, d in enumerate(s):
                angles = t.label[d], t.label[s[(i+1) % 3]], t.label[s[i-1]]
                ends[min(d, t.twin[d])].append(angles)
    return ends


@cache
def convex_at_box_edge(dot_ab, normprod, cap):
    margin = sp.simplify(fold(*cap) - sp.Rational(dot_ab)/sp.sqrt(normprod))
    assert margin.is_positive is not None, margin
    return bool(margin.is_positive)


def seam(t, ends, f, kind, k, shift, box=None):
    for i, d in enumerate(f):
        if kind in ("pyramid", "frustum"):
            side, other = 3, 3
        elif kind == "prism":
            side, other = 4, 4
        else:
            is_rectangle = ((i-shift) % 2 == 0) == (kind == "cupola")
            side, other = (4, 3) if is_rectangle else (3, 4)
        if box is not None:
            a, b = box[t.fid[d]], box[t.fid[t.twin[d]]]
            if not convex_at_box_edge(dot(a, b), dot(a,a)*dot(b,b), (k, side, other)):
                return False
        if any(not strictly_convex_pair(end, (k, side, other))
               for end in ends[min(d, t.twin[d])]):
            return False
    return True


def length_system(t):
    """Necessary shared-edge conditions using rational equations on the triangular and square grids."""
    directions = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))
    solver = z3.SolverFor("QF_LRA")
    lengths = {d: z3.Real("l" + str(d)) for d, q in enumerate(t.twin) if d < q}
    length = [lengths[min(d, q)] for d, q in enumerate(t.twin)]
    solver.add([v >= 1 for v in lengths.values()])
    for f in t.faces:
        w = {t.label[d] for d in f}
        if w == {4}:
            solver.add(length[f[0]] == length[f[2]], length[f[1]] == length[f[3]])
        if w <= {3, 6}:
            j = 0
            vectors = []
            for d in f:
                vectors.append(directions[j % 6])
                j += 6//t.label[t.follow[d]]
            assert j == 6
            for axis in zip(*vectors):
                solver.add(sum(a*length[d] for a, d in zip(axis, f)) == 0)
    return solver, length


def children(parent, box=None):
    t = CoreTopology(parent)
    ends = trivalent_ends(t)
    solver, length = length_system(t)
    allowed = defaultdict(set)
    pre = set()
    for kind, k in MOVES:
        for face, f in enumerate(t.faces):
            if len(f) != k or any(t.label[d] != k for d in f):
                continue
            fit = True
            if kind in ("cupola", "pyramid"):
                step = 1 if kind == "pyramid" else 2
                solver.push()
                solver.add([length[d] == length[f[(i+step) % k]] for i, d in enumerate(f)])
                verdict = solver.check()
                assert verdict != z3.unknown
                fit = verdict == z3.sat
                solver.pop()
            for shift in range(2 if kind in ("cupola", "cutcupola") else 1):
                try:
                    code = attach(parent, t, face, kind, k, shift)
                    u = CoreTopology(code)
                except ValueError:
                    continue
                if u.optional or not any(sorted(u.label[d] for d in g) == B for g in u.faces):
                    continue
                pre.add(code)
                if fit and seam(t, ends, f, kind, k, shift, box):
                    allowed[kind, k].add(code)
    return pre, allowed


def box_children(box_ids, small, codes):
    """Choose a cap on any one suitable panel of any of the 616 boxes."""
    generated = defaultdict(set)
    box = {darts(codes[k]) for k in box_ids}
    for k, (witness, heights) in box_ids.items():
        code = darts(codes[k])
        t = CoreTopology(code)

        def profile(frame):
            normals = [NORMALS[j] for j in frame]
            return tuple(dot(normals[t.fid[d]], normals[t.fid[q]])
                         for d, q in enumerate(t.twin) if d < q)

        # All assignments of a box map give identical dihedrals. Norm lengths
        # are fixed by facet type, so the dot products alone determine them.
        assert {profile(one) for one in assignments(initial_domains(t), obligations(t))} == {profile(witness)}
        _, result = children(code, [NORMALS[j] for j in witness])
        for kind, maps in result.items():
            generated[kind].update(maps)
    first = set.union(*generated.values())
    assert first <= box | small and len(first & small) == 75
    assert {label for label, v in generated.items() if v} == {("cupola",6),("cutcupola",6),("prism",6)}
    collar, = generated["prism", 6]
    t = CoreTopology(collar)
    top, = (i for i, f in enumerate(t.faces)
            if len(f) == 6 and all(t.label[d] == 6 for d in f)
            and all(tuple(t.label[e] for e in t.faces[t.fid[t.twin[d]]]) == (4,)*4 for d in f))
    extra = {attach(collar, t, top, "cutcupola", 6, shift) for shift in (0, 1)}
    assert len(extra) == 2 and extra <= small and not (extra & first)
    return (first & small) | extra


def prism_roofs():
    """Choose strict side-to-height comparisons, then build the four-face roofs."""
    heights = [z3.Real(f"base_side_{i}") for i in range(5)]
    solver = z3.SolverFor("QF_LRA")
    solver.add([length > 0 for length in heights])
    # The edge after each of the four obtuse corners turns by 60 degrees.
    # At vertex zero the 120-degree turn closes the directions.
    edge_directions = ((1,0), (0,1), (-1,1), (-1,0), (0,-1))
    for axis in zip(*edge_directions):
        solver.add(sum(x*length for x,length in zip(axis, heights)) == 0)
    out = {}
    orbit_words = set()
    for modes in product((-1,0,1), repeat=5):
        # Two roofs can meet only across the vertical edge at the acute corner.
        if not any(modes) or any(modes[i-1] and modes[i] for i in range(1,5)):
            continue
        solver.push()
        for mode, length in zip(modes, heights):
            if mode:
                solver.add(length > 1 if mode == 1 else length < 1)
        verdict = solver.check()
        solver.pop()
        assert verdict != z3.unknown
        if verdict != z3.sat:
            continue
        sides = [(tuple(range(5)), B), (tuple(range(5,10)), B)]
        for i, mode in enumerate(modes):
            j = (i+1) % 5
            wall = [i, j, j+5, i+5]
            if mode == 0:
                sides.append((wall, (4,)*4))
                continue
            if mode == 1:
                wall = wall[1:] + wall[:1]
            a,b,c,d = wall
            u,v = 10+2*i, 11+2*i
            sides.extend([((a,b,u),(3,)*3), ((c,d,v),(3,)*3),
                          ((b,c,v,u),(3,3,6,6)), ((d,a,u,v),(3,3,6,6))])
        code = map_code(sides,None)
        key = min(modes, modes[::-1])
        assert out.setdefault(code,key) == key
        orbit_words.add(key)
    assert len(out) == len(orbit_words)
    return out


def audit():
    codes = read_gz(OUT/"residual-core-codes.json.gz")
    box_ids = read_gz(OUT/"empty-box-corner-witnesses.json.gz")
    small = {darts(codes[k]) for k in empty_targets()-box_ids.keys()
             if max(row[0] for row in codes[k]) <= 6}
    assert len(small) == 807
    box = {darts(codes[k]) for k in box_ids}
    bases = set()
    wanted = set()
    tree = {}
    for child in small:
        ancestors = parents(child)
        tree[child] = ancestors
        if ancestors:
            wanted.add(child)
            bases.update(ancestors)
    generated = defaultdict(set)
    pre = set()
    for p in bases:
        first, result = children(p)
        pre.update(first)
        for kind, group in result.items():
            generated[kind].update(group)
    all_outputs = set.union(*generated.values())
    assert all_outputs - box == wanted
    assert len(wanted) == 202 and len(bases) == 120 and bases <= small | box
    @cache
    def leaves(c):
        if not tree.get(c):
            return frozenset([c])
        return frozenset().union(*(leaves(p) for p in tree[c]))

    named = box_children(box_ids, small, codes)
    assert named == {c for c in wanted if leaves(c) & box}
    terminals = set.union(*(set(leaves(c)) for c in wanted))
    roofs = prism_roofs()
    reflected = {darts(codes[k]) for k in read_gz(OUT/"empty-reflected-cube-witnesses.json.gz")}
    remainder = small - wanted - reflected
    assert roofs.keys() == {code for code in remainder if all(row[0] != 5 for row in code)}
    return dict(roofed_B_prisms_by_roof_count=dict(sorted(Counter(
                    sum(v != 0 for v in modes) for modes in roofs.values()).items())),
                reflected_or_caps_or_roofs=len(reflected | wanted | roofs.keys()),
                unresolved_by_these_three_rules=len(remainder-roofs.keys()),
                reached_by_one_or_two_caps_directly_from_boxes=len(named),
                terminal_parents=len(terminals), terminal_nonbox_parents=len(terminals-box),
                diminished_parents=len(bases), parents_in_box_family=len(bases & box),
                parents_in_remaining_807=len(bases & small), tested_maps=len(pre),
                accepted_maps=len(all_outputs), distinct_in_807=len(wanted),
                known_box_outputs=len(all_outputs & box),
                per_move_among_807={f"{k}_{n}": len(g & small)
                                    for (k, n), g in sorted(generated.items())})


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable verification assertions")
    print(json.dumps(audit(), indent=2))
