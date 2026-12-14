"""Generate the Two disjoint diamonds family of the Parquet Atlas.

Python 3.10+, standard library only. No input data or saved counts are needed.
Run without arguments for counts, --burnside for fixed-point counts,
--csv FILE for all triples, or --map N
for the full angle-labelled map of the N-th triple in this enumeration.
A digit k on a face means the interior angle 180 - 360/k degrees.
The opening conditions are the finite classification rules, not a numerical
test of the coordinates of one particular realization.
"""
import argparse
from collections import Counter, defaultdict
import csv
from itertools import combinations, product
import json

# A rim reversal and an exchange of the patches generate the full group.
NAMES = 'ABCDabcd'
G = ('ABCDabcd', 'CBADcbad', 'abcdABCD', 'cbadCBAD')
TOP = ('AB', 'BC', 'CD', 'AD', 'BD')
EDGES = TOP + tuple(e.lower() for e in TOP)
X = ('AB', 'CD', 'ad', 'bc')
Y = ('AD', 'BC', 'ab', 'cd')


def subsets(seq):
    for n in range(len(seq) + 1):
        for subset in combinations(seq, n):
            yield frozenset(subset)


def move(word, g):
    if word == 'R':
        return word
    if g[0].lower() == 'c':
        word = word[::-1]
    if g[0].islower():
        word = word.translate(str.maketrans('+-', '-+'))
    return word


def relabel(values, g):
    trans = str.maketrans(NAMES, g)
    return frozenset(''.join(sorted(v.translate(trans))) for v in values)


def templates():
    seen = set()
    for triple in product('0+-', repeat=3):
        w = ''.join(triple)
        if w not in seen:
            seen.update(move(w, g) for g in G)
            yield w
    yield 'R'


def eligible(w):
    extra = [x if sign == '+' else x.lower()
             for x, sign in zip('ABC', w) if sign in '+-']
    return sorted(['D', 'd'] + extra)


def available(tips):
    return [e for e in EDGES if tips.isdisjoint(e)]


def rule(w, tips):
    """Return None for free openings, (L, None) for a required hit,
    or (L, R) for the equivalence of hitting L and hitting R."""
    if not tips:
        return X, Y
    if tips == set('Dd'):
        order = {'-': -1, '0': 0, '+': 1}
        i, j = (0, 0) if w == 'R' else (order[w[0]], order[w[2]])
        left, right = ('AB', 'bc'), ('BC', 'ab')
        if i != j:
            return (left if i > j else right), None
        return (left, right) if i == 0 else None
    # Read the exceptional rows also in the exchanged and reversed labellings.
    # Every element of G is self-inverse. The tests here depend only on tips.
    for g in G:
        s = ''.join(sorted(relabel(tips, g)))
        if s in ('BD', 'ABD', 'BCD', 'ACD', 'ABCD'):
            l, r = ('ab', 'cd'), ('ad', 'bc')
        elif s in ('ACDd', 'ABCDd'):
            l, r = ('ab',), ('bc',)
        elif s in ('ABc', 'ABDc'):
            l, r = ('ad',), ('bd',)
        elif s in ('ACb', 'ACDb'):
            l, r = ('ad',), ('cd',)
        else:
            continue
        return relabel(l, g), relabel(r, g)
    return None


def valid(test, opened):
    if test is None:
        return True
    left, right = test
    hit = not opened.isdisjoint(left)
    if right is None:
        return hit
    return hit == (not opened.isdisjoint(right))


def representatives(values, group):
    return all(sorted(values) <= sorted(relabel(values, g)) for g in group)


def catalogue():
    """Quotient first by the word stabilizer, then by the tip stabilizer."""
    for w in templates():
        group = [g for g in G if move(w, g) == w]
        for tips in subsets(eligible(w)):
            if not representatives(tips, group):
                continue
            stab = [g for g in group if relabel(tips, g) == tips]
            test = rule(w, tips)
            for o in subsets(available(tips)):
                if valid(test, o) and representatives(o, stab):
                    yield w, tips, o


def burnside():
    """Count fixed points on unreduced parameter sets, including the belt."""
    totals = [0, 0, 0]
    print('Action       Templates    Cores    Types')
    for g in G:
        fixed = [0, 0, 0]
        for w in [''.join(s) for s in product('0+-', repeat=3)] + ['R']:
            if move(w, g) != w:
                continue
            fixed[0] += 1
            for s in subsets(eligible(w)):
                if relabel(s, g) != s:
                    continue
                fixed[1] += 1
                test = rule(w, s)
                fixed[2] += sum(valid(test, o) and relabel(o, g) == o
                                for o in subsets(available(s)))
        print(f'{g}     {fixed[0]:9} {fixed[1]:8} {fixed[2]:8,}')
        totals = [a + b for a, b in zip(totals, fixed)]
    assert all(x % len(G) == 0 for x in totals)
    print('Orbits       ' + ' '.join(f'{x//len(G):9,}' for x in totals))


# One octagonal disk. The rim is 01234567, and p,q,r,s,t are the five
# contacts AB,BC,BD,AD,CD respectively. Each code is read in cycle order.
DISK = [('4444', '01uv'), ('3366', '12wu'), ('3366', '70vx'),
        ('3366', 'vuyz'), ('55555', '23psw'), ('55555', '45qrp'),
        ('55555', '67xtq'), ('55555', 'ysrtz'), ('333', '34p'),
        ('333', '56q'), ('333', 'spr'), ('333', 'rqt'),
        ('6363', 'wsyu'), ('6363', 'ztxv')]


def template_faces(w):
    """Return the two disks and the cells at their join, coherently oriented."""
    faces = []
    for h in '+-':
        for code, cycle in DISK:
            f = []
            for k, v in zip(code, cycle):
                if v in '234567' and w != 'R' and w[int(v)//2 - 1] == h:
                    if k == '5':
                        f.append((v + h, 5))
                    else:
                        assert k == '3'
                        pair = [(v, 6), (v+h, 6)]
                        f.extend(pair if int(v) % 2 == 0 else pair[::-1])
                else:
                    f.append((v + h if v.isalpha() or w == 'R' else v, int(k)))
            faces.append(f if h == '+' else f[::-1])
    if w == 'R':
        for i in range(8):
            x, y = str(i), str((i+1) % 8)
            faces.append([(x+'-', 4), (y+'-', 4), (y+'+', 4), (x+'+', 4)])
    else:
        for i, h in enumerate(w, 1):
            if h == '0':
                continue
            x, y = str(2*i), str(2*i+1)
            z = [(x, 3), (y, 3), (y+h, 6), (x+h, 6)]
            faces.append(z if h == '+' else z[::-1])
    return faces


def face_map(w, tips, opened):
    """Return a list of (vertex cycle, angle word) for the specified triple."""
    assert tips <= set(eligible(w)) and opened <= set(available(tips))
    assert valid(rule(w, tips), opened)
    faces = template_faces(w)
    pent = dict(zip(NAMES, (4, 5, 6, 7, 18, 19, 20, 21)))
    owner = {}
    for name, i in pent.items():
        f = faces[i]
        for j, (v, _) in enumerate(f):
            for u, _ in (f[j-1], f[(j+1) % 5]):
                owner[v, u] = name
    # First split the designated contacts and all contacts incident to tips.
    splits = {}
    for h in '+-':
        for v, edge in zip('pqrst', ('AB', 'BC', 'BD', 'AD', 'CD')):
            e = edge if h == '+' else edge.lower()
            if e in opened or not tips.isdisjoint(e):
                splits[v+h] = e
    def split(f):
        for j, (v, k) in enumerate(f):
            if v not in splits:
                yield v, k
                continue
            a, b = owner[v, f[j-1][0]], owner[v, f[(j+1) % len(f)][0]]
            if a == b:
                assert k == 5
                yield v+a, 5
            else:
                assert k == 3 and {a, b} == set(splits[v])
                yield v+a, 6
                yield v+b, 6
    cells = [list(split(f)) for f in faces]
    # Contract each selected pentagon, merging the two 120-degree corners
    # on each of its adjacent faces into a single 60-degree corner.
    apex = {v: 'tip'+p for p in tips for v, _ in cells[pent[p]]}
    assert len(apex) == 5*len(tips)
    answer, ids = [], {}
    for i, f in enumerate(cells):
        if i in {pent[p] for p in tips}:
            continue
        ring, angles = [], []
        for j, (v, k) in enumerate(f):
            if v in apex:
                v = apex[v]
                if apex.get(f[j-1][0]) == v:
                    continue
                u, l = f[(j+1) % len(f)]
                assert k == l == 6 and apex.get(u) == v
                k = 3
            ring.append(ids.setdefault(v, len(ids)))
            angles.append(k)
        assert len(set(ring)) == len(ring) >= 3
        assert sum(60 // k for k in angles) == 60
        answer.append((ring, angles))
    sides = Counter((a,b) for f,_ in answer for a,b in zip(f, f[1:]+f[:1]))
    assert all(n == sides[b,a] == 1 for (a,b), n in sides.items())
    assert len(ids) - len(sides)//2 + len(answer) == 2
    return answer


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--burnside', action='store_true')
    mode.add_argument('--csv', metavar='FILE')
    mode.add_argument('--map', metavar='N', type=int)
    args = parser.parse_args()
    if args.burnside:
        return burnside()
    items = list(catalogue())
    if args.map is not None:
        if not 1 <= args.map <= len(items):
            parser.error(f'N must be in 1..{len(items)}')
        w, s, o = items[args.map-1]
        print(json.dumps(dict(template=w, tips=sorted(s), openings=sorted(o),
                              faces=face_map(w,s,o))))
        return
    if args.csv:
        with open(args.csv, 'w', newline='') as out:
            writer = csv.writer(out)
            writer.writerow(['index','template','tips','openings'])
            for i, (w,s,o) in enumerate(items, 1):
                writer.writerow([i, w, ''.join(sorted(s)), ' '.join(sorted(o))])
    counts = Counter(w for w, _, _ in items)
    cores = defaultdict(set)
    for w,s,_ in items:
        cores[w].add(s)
    print('word   tips     cores    types')
    for w,n in counts.items():
        print(f"{w:5}  {''.join(eligible(w)):7} {len(cores[w]):5} {n:8,}")
    print(f"Total          {sum(map(len,cores.values())):5} {len(items):8,}")


if __name__ == '__main__':
    main()
