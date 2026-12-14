"""Count contact arrangements surviving three consecutive forced 60-degree gaps.

An isolated point contact has two complementary sectors, each 60 degrees.
Each such sector forces its two sides to share one face. A run of three
forces a triangle, which must be the entire boundary circuit. The same
test can include the marked exceptional double corner for P=11.
"""
from collections import defaultdict
from argparse import ArgumentParser
from pathlib import Path
from time import process_time
import json
from contacts import connected,Component,bundles,layouts,keys,inspect


def gap_test(part):
    data=inspect(part.faces)
    points=set(data['at'])-part.eligible
    double={x for x in part.eligible if len(data['at'][x])==2}
    forbidden=set()
    for r in part.rings:
        if len(r)==3:
            continue
        for i in range(len(r)):
            window=(r[i-2],r[i-1],r[i])
            if all(x in points for x in window):
                return False,set()
            for x in window:
                if x in double and all(y==x or y in points for y in window):
                    forbidden.add(x)
    return True,forbidden


def count():
    start=process_time()
    all_parts=connected(6)
    ids={f:(q,j) for q,level in enumerate(all_parts) for j,f in enumerate(level)}
    components=[Component(f,ids) for level in all_parts[1:] for f in level]
    for a in components:
        a.ok,a.forbidden=gap_test(a)
    results=defaultdict(dict)
    for group in bundles(components,6):
        q=sum(a.q for a in group)
        n=sum(a.n for a in group)
        parts=sorted(group,key=lambda a:-a.b)
        forest=all(a.b==1 and not a.triple for a in parts)
        passed=all(a.ok for a in parts)
        for ports,cap in layouts(parts):
            def record(kind,v,mark):
                i,x=mark
                pair=tuple(keys(parts,ports,cap,mark))
                stats=(passed,passed and (i<0 or x not in parts[i].forbidden),forest,pair[0]==pair[1])
                stored=results[kind,v].setdefault(min(pair),stats)
                assert stored==stats
            record('P12',60-q,(-3,-1))
            if n<=11 and 56-q>=50:
                for j,c in enumerate(cap):
                    if c>=1:
                        record('P11-off',56-q,(-1,j))
            if n<=11 and 55-q>=50:
                for j,c in enumerate(cap):
                    if c>=2:
                        record('P11-on',55-q,(-2,j))
                for i,(a,row) in enumerate(zip(parts,ports)):
                    for x in a.eligible:
                        for j,r in enumerate(a.rings):
                            if x in r and cap[row[j]]>=1:
                                record('P11-on',55-q,(i,x))
    rows=[]
    for (kind,v),group in sorted(results.items(),reverse=True):
        values=list(group.values())
        rows.append(dict(case=kind,V=v,total=len(values),
                         survives_point_test=sum(s[0] for s in values),
                         survives_including_mark=sum(s[1] for s in values),
                         forest_total=sum(s[2] for s in values),
                         forest_survives_point_test=sum(s[0] and s[2] for s in values),
                         forest_surviving_mirror_fixed=sum(s[0] and s[2] and s[3] for s in values)))
    return dict(scope='Balanced contact arrangements up to reflection, local sectors only.',
                counts=rows,cpu_seconds=round(process_time()-start,3))


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    parser.add_argument('--compare',type=Path)
    args=parser.parse_args()
    doc=count()
    if args.compare:
        old=json.loads(args.compare.read_text())['counts']
        assert len(doc['counts'])==len(old)
        for a,b in zip(doc['counts'],old):
            assert (a['case'],a['V'],a['total'],a['forest_total'])==(
                b['case'],b['V'],b['reflection_classes'],b['no_triple_forest'])
    if args.output:
        args.output.write_text(json.dumps(doc,indent=2)+'\n')
    for row in doc['counts']:
        print(*row.values())
