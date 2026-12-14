"""Generate elementary openings where each parent vertex has at most two copies.

Input: an oriented, realizable sphere map with at least one R and Z.
The default demonstration takes the seven independently enumerated
rectangle-rooted terminals at deficits 12,11,10. No comparison archive.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, product
import json
from pathlib import Path
from typing import NamedTuple

from certify import HERE, check
from elementary import dimension, quotient, key, edges, direct_length_test
from finish_mixed import as_jsonl, boxes, decide, links
from compare import audit
from grow import compatible_maps
from lengths import OpeningLengths, _positive
from flint import fmpz_mat

BASE = HERE.parents[3]/'output/z-universal/strict'
SUPPLEMENT = {3:6,4:4,6:3}
ANGLE = {3:60,4:90,5:108,6:120}


class Split(NamedTuple):
    slots: dict     # face -> (incoming copy, outgoing copy)
    marks: dict     # neighbor -> 4 for R or 3 for the A/Z alternatives
    tips: tuple     # indices of T faces cut at this vertex
    angles: dict    # neighbor -> angle at the globally chosen bank


def admissible(w):
    angles = [ANGLE[k] for k in w]
    return 3 <= len(w) <= 5 and 2*max(angles) < sum(angles) < 360


def options(v, faces, turn):
    rays, fs, labs = [], [], []
    neighbor = min(turn)
    while neighbor not in rays:
        rays.append(neighbor)
        f, a, neighbor = turn[neighbor]
        fs.append(f)
        labs.append(a)
    n = len(rays)
    check(neighbor == rays[0] and n == len(turn))
    yield Split({f:(0,0) for f in fs}, {}, (), {})

    # Alternating even rays and odd face sectors. A cut at a sector
    # is possible only for a T, changing its 3 to a pair of 6's.
    slots = [2*i for i in range(n)] + [2*i+1 for i,f in enumerate(fs) if len(faces[f][0]) == 3]
    for lo, hi in combinations(sorted(slots), 2):
        cuts = (lo,hi)
        def side(j):
            return int(not lo < j < hi)
        pairs = {f: ((side((2*i+2)%(2*n)),side(2*i)) if 2*i+1 in cuts
                     else (side(2*i+1),)*2) for i,f in enumerate(fs)}
        inner = tuple(labs[i] for i in range(n) if lo < 2*i+1 < hi)
        outer = tuple(labs[i] for i in range(n) if 2*i+1 < lo or 2*i+1 > hi)
        tips = tuple(fs[j//2] for j in cuts if j%2)
        for a,b in product(*[((6,) if j%2 else (3,4,6)) for j in cuts]):
            aa,bb = (6 if j%2 else SUPPLEMENT[t] for j,t in zip(cuts,(a,b)))
            if not (admissible((a,)+inner+(b,)) and admissible((aa,)+outer+(bb,))):
                continue
            # At a ray it is the angle on the face traversing the old
            # edge from lower index to higher that names the chosen bank.
            angles = {}
            for cut,t in zip(cuts,(a,b)):
                if cut%2:
                    continue
                k = cut//2
                low = v < rays[k]
                bank = fs[k] if low else fs[k-1]
                slot = pairs[bank][int(low)]
                angles[rays[k]] = t if not slot else SUPPLEMENT[t]
            yield Split(pairs, {u:min(t,SUPPLEMENT[t]) for u,t in angles.items()}, tips, angles)


def tables(faces):
    turns = {}
    for f,(vs,ws) in enumerate(faces):
        for i,v in enumerate(vs):
            turns.setdefault(v,{})[vs[(i+1)%len(vs)]] = (f,ws[i],vs[i-1])
    return {v:list(options(v,faces,row)) for v,row in turns.items()}


def split(faces,row):
    offset = max(row)+1
    out, zero, side = [], set(), {}
    for i,(v,w) in enumerate(faces):
        vs, ws = [], []
        for j,x in enumerate(v):
            a,b = row[x].slots[i]
            vs.append(x+offset*a)
            if a != b:
                check(len(v)==3)
                vs.append(x+offset*b)
                ws.extend((6,6))
            else:
                ws.append(w[j])
            y = v[(j+1)%len(v)]
            side[x,y] = (vs[-1],y+offset*row[y].slots[i][0])
        out.append((vs,ws))
    for x,s in row.items():
        if s.tips or s.marks:
            zero.add((x,x+offset))
        for y,t in s.angles.items():
            if y<=x:
                continue
            a,b = side[x,y]
            c,d = side[y,x]
            u = row[y].angles[x]
            check(abs(a-d)==abs(b-c)==offset)
            out.append(([b,a,d,c],[u,t,SUPPLEMENT[t],SUPPLEMENT[u]]))
    return out,zero


def elementary_solution(test, row):
    """Project out arbitrary old length increments. A strip with parallel
    banks of equal length (A or R) has zero difference in this matrix.
    """
    cuts = [(f,v) for v,state in row.items() for f in state.tips]
    strips = []
    for x,state in row.items():
        for y,t in state.angles.items():
            if y<=x:
                continue
            u = row[y].angles[x]
            if t==4 or t!=u:  # R or A
                strips.append((x,y,'R'))
            else:
                strips.append((x,y,'Z') if t==3 else (y,x,'Z'))
    if not cuts and not strips:
        return False
    cols,_ = test._matrix(cuts,strips)
    # The matrix represents a map over Q(sqrt(5)), in rational pairs.
    # Elementary iff the space of new lengths is exactly one dimensional.
    if len(cols)==2:
        return not any(any(c) for c in cols)
    return fmpz_mat(cols).rank()==len(cols)-2 and _positive(cols)


def candidates(faces, counts):
    audit(faces)
    test = OpeningLengths(faces)
    code = key(faces)
    m = dimension(faces)
    seen = set()
    for row in compatible_maps(faces,tables(faces)):
        if not any(s.tips or s.marks for s in row.values()):
            continue
        counts['assignments'] += 1
        if not elementary_solution(test,row):
            continue
        counts['positive_elementary'] += 1
        fs, zero = split(faces,row)
        # Direct independent checks of the expansion and its projected lengths.
        audit(fs)
        k = key(fs)
        if k in seen:
            continue
        seen.add(k)
        check(dimension(fs)==m+1)
        check(key(quotient(fs,zero))==code)
        check(direct_length_test(fs,{e for v,w in fs for e in edges(v)}))
        counts['distinct'] += 1
        yield dict(faces=fs,zero=sorted(zero))


def run(inputs,out,workers=1,replay=False):
    counters = {}
    children = []
    for name,f in inputs:
        counts = counters[name] = Counter()
        for child in candidates(f,counts):
            children.append(dict(source=name,**child))
    path = out/'matching-verdicts.jsonl'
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
    report = dict(scope="Elementary openings with at most two copies per parent vertex",
                  by_source=counters,total=total,distinct_types=len({key(c['faces']) for c in types}))
    if not replay:
        out.mkdir(parents=True,exist_ok=True)
    for dest,txt in [(path,as_jsonl(results)),(out/'matching-types.jsonl',as_jsonl(types)),
                     (out/'matching-summary.json',json.dumps(report,indent=2)+'\n')]:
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
