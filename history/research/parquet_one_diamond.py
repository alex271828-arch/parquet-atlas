"""One diamond and its extensions. Python 3.10+ and parquet-one-diamond.json.
The JSON stores labelled complementary disks and local rules, no list of types.
--csv FILE writes canonical triples, --map N reconstructs an angle-labelled
map, --burnside counts fixed opening patterns on the remaining contacts.
"""
import argparse
from collections import Counter
import csv
from itertools import combinations
import json
from pathlib import Path

# Start with the six-face disk A,B,C,D and two triangles. Attach a parallelogram,
# a trapezoid and a parallelogram along D to obtain the common nine-face disk.
DISK = [([10,11,12,13,0],[5]*5),([0,1,2,3,14],[5]*5),
        ([3,4,5,6,7],[5]*5),([7,8,9,10,14],[5]*5),
        ([0,14,10],[3]*3),([3,7,14],[3]*3),
        ([8,7,6,15],[6,3,6,3]),([15,16,9,8],[3,3,6,6]),
        ([11,10,9,16],[6,3,6,3])]
RIM = [0,1,2,3,4,5,6,15,16,11,12,13]
EDGES = {4:'AB AD BC BD CD', 5:'AB AD BC BD CD EF',
         6:'AB AD AE BC BD CD CF', 7:'AB AD AE BC BD CD'}


def forms():
    root = Path(__file__).resolve().parent
    for folder in (root, root.parent/'output'):
        src = folder/'parquet-one-diamond.json'
        if src.is_file():
            return json.loads(src.read_text())
    raise FileNotFoundError('Place parquet-one-diamond.json beside this program.')


def subsets(seq):
    for k in range(len(seq)+1):
        yield from combinations(sorted(seq),k)


def image(items,g):
    return tuple(sorted(''.join(sorted(g[c] for c in word)) for word in items))


def group(form):
    return [dict(zip(form['letters'],p)) for p in form['symmetries']]


def tips(form):
    """Select the least spelling in each orbit of permitted subsets."""
    G = group(form)
    for s in subsets(form['eligible']):
        if any(image(s,g)<s for g in G):
            continue
        if form['full_only']:
            if set(s)!=set(form['eligible']):
                continue
        elif not any(set(s)<=set(m) for m in form['maximal']):
            continue
        yield s


def available(form,s):
    return [e for e in EDGES[form['shape']].split() if set(s).isdisjoint(e)]


def allowed(rule,o):
    if not rule:
        return True
    left = not set(o).isdisjoint(rule[1])
    return left if rule[0]=='hit' else left == (not set(o).isdisjoint(rule[2]))


def cores(data):
    for f in data:
        for s in tips(f):
            st = [g for g in group(f) if image(s,g)==s]
            es = available(f,s)
            rule = f['conditions'].get(''.join(s),[])
            yield f,s,st,es,rule


def catalogue(data):
    for i,(f,s,st,es,rule) in enumerate(cores(data),1):
        for o in subsets(es):
            if allowed(rule,o) and all(image(o,g)>=o for g in st):
                yield i,f,s,o


def burnside(data):
    result = Counter()
    for f,s,st,es,rule in cores(data):
        action = {tuple(image([e],g)[0] for e in es) for g in st}
        O = [o for o in subsets(es) if allowed(rule,o)]
        counts = [sum(tuple(sorted(d[e] for e in o))==o for o in O)
                  for d in (dict(zip(es,p)) for p in action)]
        counts.remove(len(O))
        key = (len(O),*sorted(counts))
        result[key] += 1
    print('Cores  Order  Aggregate fixed counts (identity first)  Types')
    total = 0
    for n in sorted(set(map(len,result))):
        vec = [sum(a[i]*r for a,r in result.items() if len(a)==n) for i in range(n)]
        assert sum(vec)%n==0
        total += sum(vec)//n
        print(sum(r for a,r in result.items() if len(a)==n),n,vec,sum(vec)//n)
    print('Total',total)


def face_map(form,selected,o):
    """Rebuild the full labelled map after restoring tips and opening contacts."""
    tips,opened = set(selected),set(o)
    faces = [list(zip(v,w)) for v,w in DISK+form['complement']]
    pent = dict(zip(form['letters'],form['faces']))
    owner = {}
    for name, i in pent.items():
        f = faces[i]
        for j, (v, _) in enumerate(f):
            for u, _ in (f[j-1], f[(j+1) % 5]):
                owner[v, u] = name
    # First split the designated contacts and all contacts incident to tips.
    splits = {}
    for e in EDGES[form['shape']].split():
        if e in opened or not tips.isdisjoint(e):
            x,y = e
            v, = {v for v,k in faces[pent[x]]} & {v for v,k in faces[pent[y]]}
            splits[v] = e
    def split(f):
        for j, (v, k) in enumerate(f):
            if v not in splits:
                yield v, k
                continue
            a, b = owner[v, f[j-1][0]], owner[v, f[(j+1) % len(f)][0]]
            if a == b:
                assert k == 5
                yield (v,a), 5
            else:
                assert k == 3 and {a, b} == set(splits[v])
                yield (v,a), 6
                yield (v,b), 6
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
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--map',type=int,metavar='N')
    mode.add_argument('--csv',metavar='FILE')
    mode.add_argument('--burnside',action='store_true')
    args=parser.parse_args()
    data=forms()
    if args.burnside:
        return burnside(data)
    rows=list(catalogue(data))
    if args.csv:
        with open(args.csv,'w',newline='') as out:
            w=csv.writer(out)
            w.writerow(['type','shape','template','form','core','tips','openings'])
            for n,(i,f,s,o) in enumerate(rows,1):
                w.writerow([n,f['shape'],f['template'],f['form'],i,''.join(s),' '.join(o)])
    elif args.map is not None:
        if not 1<=args.map<=len(rows):
            parser.error('Select a type between 1 and '+str(len(rows)))
        i,f,s,o=rows[args.map-1]
        print(json.dumps(dict(type=args.map,shape=f['shape'],template=f['template'],
                    form=f['form'],core=i,tips=s,openings=o,faces=face_map(f,s,o))))
    else:
        print('Shape  Templates  Forms  Cores  Types')
        for k in EDGES:
            fs=[f for f in data if f['shape']==k]
            sub=[i for i,f,s,o in rows if f['shape']==k]
            print(k,len(set(f['template'] for f in fs)),len(fs),len(set(sub)),len(sub))
        print('Total',len(set(f['template'] for f in data)),len(data),len(set(i for i,f,s,o in rows)),len(rows))
        print('By number of openings',dict(sorted(Counter(len(o) for i,f,s,o in rows).items())))


if __name__=='__main__':
    main()
