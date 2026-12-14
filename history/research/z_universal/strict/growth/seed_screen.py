"""Necessary conditions for ANY descendant with R, Z and 3 <= d <= 9.

Use counts of odd h at all vertices. At d = 0 additionally match the
old rays carrying rectangle strips. In particular a regular five-acute
apex that spends a unit of deficit must cut the opposite triangle.
The screen applies directly to an ancestor, even through several steps.
Run seed_boundary.py first. No comparison catalogue is used.

Proof of the rectangle test at d = 0
------------------------------------

By the simultaneous contraction lemma, an ancestor reached through any
number of steps is a direct contraction. Take a parent without R. At a
parent vertex of defect 12j+30h suppose k pentagons disappear, leaving m
copies in the child. Additivity of normal-cone area gives
    sum j_i = j+5k,     sum h_i = h-2k,     m <= j+h+3k,
since each child vertex has j_i+h_i >= 1. Here h=0 off the apices. In a
fiber, entries of the outer walk are the ends of inserted strips or tips
cut off old triangles. A strip contributes complementary angles to the
two endpoints. A rectangle in the child must be an inserted strip or
an entire disappearing face. The latter cannot occur in this case.

* At h=0, the copies all have h_i=0, k=0 and m<=j<=3. A copy with a
  right angle must therefore have the multiset 3445. For j=1 there
  is no split. A split into two copies has just one new edge whose two
  sides must both be rectangle ends if one is. Thus each copy inherits
  a 3 and a 5, leaving the opposite-ray choices at a 3355 vertex. In
  particular j=3 cannot split into two copies with a rectangle.
  For j=m=3 each copy inherits one 5. If the disappearing graph is a
  path, the middle copy has four strip incidences besides the 5 and
  cannot have a right angle. Every strip would touch this copy, so
  none is R. If the graph is a triangle, the three outer entries are
  strip ends. One R forces all three, one per old ray, with a new T.

* At an apex h=2 and j=0. For k=1 the five vertices of the pentagon
  exhaust the bound m<=5. There are no other internal edges since no
  chord inside the pentagon is a polytope edge. Each h_i=0, j_i=1.
  If a strip is R, both endpoints have stars 3445. Their other right
  angles have to come from the adjacent strip ends. Thus all five
  entries are R separated by one old acute sector each. For k=0 the
  apex either persists or splits into two copies of h_i=1. The latter
  need one right angle each, by parity and the single new edge. One
  entry is R. The other entry is a cut triangle or an oblique strip.

* The oblique strip is impossible. Write e_0,...,e_4 for the five old
  unit rays, with the R on e_0. All links here are regular, by the
  equality-case apex theorem and, for the no-Z list, the checks in
  seed_small.py. Thus consecutive dot products are 1/2 and the others
  are c=(1-sqrt(5))/4. An oblique strip must lie on e_2 or e_3, since
  four old acute sectors plus R and another angle already exceed 360.
  Take e_2 by reflection. The unit new edge q directed from the copy
  receiving two old sectors to the other must satisfy
                q.e_0=0,       q.e_2=-1/2.
  One solution is e_3-e_2, tangent to an uncut old face. The other,
  obtained by reflecting in span(e_0,e_2), is
           (c e_0 - c^2 e_2)/(1-c^2) - e_3.
  Its scalar product with every incident outer face normal is strictly
  positive, since e_0,e_2,e_3 span space. This leaves the supporting
  halfspace of each old face incident to the first copy. Consequently
  the second entry must be a cut triangle. The labels on both copies
  require two old acute sectors each, so the cut must be opposite e_0.

Only these last two-copy splits spend deficit. Opening an apex into a
pentagon trades one apex for one pentagon, preserving p+u. Thus a direct
opening to d requires d distinct cut apices. A triangle cannot be cut
twice. The necessary test records the R rays and forced cuts only. It
relaxes all other restrictions. It is valid even for a composite step.
"""
from collections import Counter, defaultdict
from pathlib import Path
import argparse
import json

from seed_boundary import OUT, check, links, inventory, signature, write, jsonl


def odd_lower_bound(faces):
    # In one fiber h = sum(h_i)+2k where k whole pentagons disappear.
    # Thus odd parent h forces at least one odd child. Only non-apices
    # can have odd h. Their total h in the child is twice its deficit.
    _, fans = links(faces)
    # h=12-2n3-3n4-4n5-4n6, so its parity equals that of n4.
    n = sum(w.count('4') % 2 for w, _ in fans)
    check(n % 2 == 0)
    return n//2


def rays(faces):
    """The parent has d=0, p<=9, no rectangles and regular 33333 links."""
    turns = defaultdict(dict)
    for j, (v,w) in enumerate(faces):
        for i, x in enumerate(v):
            turns[x][v[i-1]] = (w[i], v[(i+1) % len(v)], j)
    menus = {}
    for v, turn in turns.items():
        a, r, f = [], [], []
        u = min(turn)
        for _ in turn:
            r.append(u)
            t, u, j = turn[u]
            a.append(t)
            f.append(j)
        star = ''.join(map(str, sorted(a)))
        # An option is the set of rays carrying R strips and the
        # unique old T cut there, or -1 when there is no forced cut.
        options = [(frozenset(), -1)]
        if star == '33333':
            for i, x in enumerate(r):
                j = f[(i+2) % 5]
                if len(faces[j][0]) == 3:
                    options.append((frozenset([x]), j))
            # If all five tips become a new pentagon and one ray
            # carries R, each vertex of the pentagon needs two R ends.
            options.append((frozenset(r), -1))
        elif star == '3355':
            # Two copies each receive a 3, a 5 and two R ends.
            for i in (0, 1):
                if a[i] != a[i+1] and a[i+2] != a[(i+3) % 4]:
                    options.append((frozenset([r[i], r[i+2]]), -1))
        elif star == '555':
            # A triangular split with R along all three rays.
            options.append((frozenset(r), -1))
        else:
            check(star in {'33335', '3356', '566', '556'})
        menus[v] = options

    def visit(left):
        while True:
            reduced = {}
            for v, choices in left.items():
                feasible = [(s,t) for s,t in choices
                            if all(any((u in s) == (v in q) and (t < 0 or t != j)
                                       for q,j in left[u]) for u in turns[v])]
                if not feasible:
                    return 0
                reduced[v] = feasible
            if left == reduced:
                break
            left = reduced
        # One unit of deficit per apex split into exactly two copies.
        if sum(any(t >= 0 for s,t in z) for z in left.values()) < 3:
            return 0
        choices = [(len(z),v) for v,z in left.items() if len(z)>1]
        if not choices:
            d = sum(z[0][1] >= 0 for z in left.values())
            return 1 << d if 3 <= d <= 9 else 0
        _, v = min(choices)
        ans = 0
        for t in left[v]:
            ans |= visit({**left, v: [t]})
        return ans

    mask = visit(menus)
    return [d for d in range(3,10) if mask & (1 << d)]


def eligible(faces):
    _, d, p, u, v = inventory(faces)
    if p > 9:
        return []
    if d == 0:
        check('R' not in signature(faces))
        return rays(faces)
    return list(range(max(3, odd_lower_bound(faces)), min(13-p, 10)))


def run(out, replay=False):
    records = list(map(json.loads, (out/'boundary.jsonl').read_text().splitlines()))
    table, rows = defaultdict(Counter), []
    for r in records:
        counts = table[r['family']]
        counts['eligible_before'] += 1
        counts['terminal_before'] += r['terminal']
        ds = eligible(r['faces'])
        if ds:
            counts['eligible_after'] += 1
            counts['terminal_after'] += r['terminal']
            rows.append({**r, 'target_d': ds})
    z = dict(scope='Necessary ancestor conditions only. Targets have R,Z and 3 <= d <= 9.',
             families=table, totals=sum(table.values(),Counter()))
    write(out/'screened.jsonl', jsonl(rows), replay)
    write(out/'screened-terminals.jsonl', jsonl([r for r in rows if r['terminal']]), replay)
    write(out/'screen-summary.json', json.dumps(z, indent=2)+'\n', replay)
    print(json.dumps(z, indent=2))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    run(args.output, args.verify)
