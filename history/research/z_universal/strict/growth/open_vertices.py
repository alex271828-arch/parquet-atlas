"""Elementary openings into edges and single faces, one strip per parent edge.

Input consists of realizable oriented maps with R and Z. The generator
takes no catalogue as input. Each parent vertex stays intact or opens
into an edge or the boundary of one new face. The default controls
are the seven independently produced terminals at d=12,11,10.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, product
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import NamedTuple

from certify import HERE, check
from elementary import key, edges, direct_length_test, quotient
from finish_mixed import as_jsonl, boxes, decide, links
from compare import audit
from grow import compatible_maps
from propagation import variables, compress, forced, lifted_columns
from run import menu

BASE = HERE.parents[3]/'output/z-universal/strict'
SUPPLEMENT = {3:6,4:4,6:3}
ANGLE = {3:60,4:90,5:108,6:120}
# Zero denotes the empty sector inside a split into two vertices.
WORDS = {2: ((0,0),), 3: ((3,3,3),), 5: ((5,)*5,),
         4: ((4,4,4,4),(3,6,3,6),(6,3,6,3),(3,3,6,6),
             (3,6,6,3),(6,6,3,3),(6,3,3,6))}


class Fan(NamedTuple):
    slots: dict    # face -> (incoming and outgoing vertex copy)
    marks: dict    # neighbor -> 4 for a rectangle, 3 for A or Z
    tips: tuple    # old triangles truncated at this vertex
    angles: dict   # neighbor -> angle on the bank directed low to high
    new: tuple     # cyclic word on the new polygon, or () or (0,0)


def valid(link):
    a = [ANGLE[x] for x in link]
    return 3 <= len(a) <= 5 and 2*max(a) < sum(a) < 360


def local(v,faces,turn):
    rays, fs, labs = [], [], []
    x = min(turn)
    while x not in rays:
        rays.append(x)
        f,t,x = turn[x]
        fs.append(f)
        labs.append(t)
    n = len(fs)
    check(x == rays[0] and n == len(turn))
    yield Fan({f:(0,0) for f in fs}, {}, (), {}, ())

    # A cut between copies can be placed on a ray (one strip)
    # or in a triangular sector (one new short base).
    slots = sorted([2*i for i in range(n)] +
                   [2*i+1 for i,f in enumerate(fs) if len(faces[f][0])==3])
    for m,words in WORDS.items():
        for cuts in combinations(slots,m):
            # Copy j lies between cuts j and j+1. Enter a split triangle
            # on the copy after its cut and exit on the preceding one.
            side = [(sum(c < 2*i+1 for c in cuts)-1)%m for i in range(n)]
            pairs = {f: (((side[i]+1)%m,side[i]) if 2*i+1 in cuts else (side[i],)*2)
                     for i,f in enumerate(fs)}
            inner = [tuple(labs[i] for i in range(n) if 2*i+1 not in cuts and side[i]==j)
                     for j in range(m)]
            tips = tuple(fs[k//2] for k in cuts if k%2)
            for a in product(*[((6,) if k%2 else (3,4,6)) for k in cuts]):
                b = [6 if k%2 else SUPPLEMENT[t] for k,t in zip(cuts,a)]
                for w in words:
                    if not all(valid(inner[i]+(a[i],b[(i+1)%m])+((w[i],) if m>2 else ()))
                               for i in range(m)):
                        continue
                    angles = {rays[k//2]:t if v<rays[k//2] else SUPPLEMENT[t]
                              for k,t in zip(cuts,a) if not k%2}
                    marks = {x:min(t,SUPPLEMENT[t]) for x,t in angles.items()}
                    yield Fan(pairs,marks,tips,angles,w)


def options(faces):
    turns = {}
    for f,(vs,ws) in enumerate(faces):
        for i,v in enumerate(vs):
            turns.setdefault(v,{})[vs[(i+1)%len(vs)]] = (f,ws[i],vs[i-1])
    return {v:list(local(v,faces,row)) for v,row in turns.items()}


def expand(faces,row):
    offset = max(row)+1
    out, zero, banks = [], set(), {}
    for f,(v,w) in enumerate(faces):
        vs,ws = [],[]
        for i,x in enumerate(v):
            a,b = row[x].slots[f]
            vs.append(x+offset*a)
            if a!=b:
                check(len(v)==3)
                vs.append(x+offset*b)
                ws.extend((6,6))
            else:
                ws.append(w[i])
            y = v[(i+1)%len(v)]
            banks[x,y] = (vs[-1],y+offset*row[y].slots[f][0])
        out.append((vs,ws))
    for x,s in row.items():
        n = len(s.new)
        vs = [x+i*offset for i in range(n)]
        if n>=3:
            out.append((vs,list(s.new)))
        if n:
            zero.update(edges(vs))
        for y,t in s.angles.items():
            if y<=x:
                continue
            a,b = banks[x,y]
            c,d = banks[y,x]
            u = row[y].angles[x]
            out.append(([b,a,d,c],[u,t,SUPPLEMENT[t],SUPPLEMENT[u]]))
    return out,zero


def allowed_fans():
    with TemporaryDirectory() as folder:
        table = Path(folder)/'table'
        words,_,_ = menu(table)
        rows = table.read_text().splitlines()
    n,l = map(int,rows[0].split())
    allowed = set()
    for line in rows[3+n:3+n+l]:
        a = line.split()
        allowed.add(tuple(words[int(a[3+2*i])] for i in range(int(a[2]))))
    return allowed


def passes(fs,allowed):
    turn = {(v[i],v[i-1]):(str(t),v[(i+1)%len(v)]) for v,w in fs for i,t in enumerate(w)}
    for vs,w in fs:
        collar = []
        for i,x in enumerate(vs):
            y = start = vs[i-1]
            word = ''
            while True:
                a,y = turn[x,y]
                word += a
                if y==start:
                    break
                check(len(word)<5)
            collar.append(word)
        if tuple(collar) not in allowed:
            return False
    return True


def minimal(faces,zero):
    # A smaller zero set would preserve all area faces of the given
    # three-dimensional parent. Look for one via the sink lemma.
    c,z,p = variables(faces)
    bits,sinks,_ = compress(c,z,p)
    cols = lifted_columns(bits,z,p)
    target = {bits[c[e]] for e in zero}
    for s in sinks:
        if s in target and forced(bits,z,cols,s)<target:
            return False
    return True


def candidates(faces,counts,allowed):
    audit(faces)
    code = key(faces)
    seen = set()
    for row in compatible_maps(faces,options(faces)):
        if not any(s.new for s in row.values()):
            continue
        counts['assignments'] += 1
        f,z = expand(faces,row)
        if not passes(f,allowed):
            continue
        counts['collars'] += 1
        audit(f)
        check(key(quotient(f,z))==code)
        if not direct_length_test(f,{e for v,w in f for e in edges(v)}):
            continue
        counts['positive'] += 1
        if not minimal(f,z):
            continue
        counts['elementary'] += 1
        k = key(f)
        if k in seen:
            continue
        seen.add(k)
        counts['distinct'] += 1
        yield dict(faces=f,zero=sorted(z))


def run(inputs,out,workers=1,replay=False):
    allowed = allowed_fans()
    counters = {}
    children = []
    for name,f in inputs:
        counts = counters[name] = Counter()
        for child in candidates(f,counts,allowed):
            children.append(dict(source=name,**child))
    path = out/'fan-verdicts.jsonl'
    old = [json.loads(l) for l in path.read_text().splitlines()] if replay else [None]*len(children)
    lines = boxes([links(c['faces']) for c in children]) if children else []
    check(len(children)==len(old)==len(lines))
    jobs = [(i,c['faces'],line,r) for i,(c,line,r) in enumerate(zip(children,lines,old),1)]
    with ProcessPoolExecutor(workers) as pool:
        results = list((pool.map if workers>1 else map)(decide,jobs))
    types = []
    for i,(c,r) in enumerate(zip(children,results),1):
        counters[c['source']][r['status']] += 1
        if r['status']=='realized':
            types.append(dict(line=i,**c))
    total = sum(counters.values(),Counter())
    report = dict(scope="Elementary edge or single-face openings with at most one strip on each parent edge",
                  by_source=counters,total=total,distinct_types=len({key(c['faces']) for c in types}))
    if not replay:
        out.mkdir(parents=True,exist_ok=True)
    for dest,txt in [(path,as_jsonl(results)),(out/'fan-types.jsonl',as_jsonl(types)),
                     (out/'fan-summary.json',json.dumps(report,indent=2)+'\n')]:
        if replay:
            check(dest.read_text()==txt)
        else:
            dest.write_text(txt)
    print(report)
    return report


def controls():
    for d in [12,11,10]:
        path = BASE/f'terminal-growth/d{d}/terminal-types{d}.jsonl'
        for r in map(json.loads,path.read_text().splitlines()):
            yield f"d{d}.{r['line']}", r['faces']


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--folder',type=Path,default=BASE/'terminal-growth/openings')
    parser.add_argument('--workers',type=int,default=1)
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args()
    run(controls(),args.folder,args.workers,args.verify)
