"""Check rank and strict positivity exactly for a worker stream of closed maps."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from rank import system
from parquet_sixty_q27_contract_maps import canonical


def test(code):
    p,n,rows=system(code)
    assert p==0
    pivots={}
    for row in rows:
        while row:
            x=min(row)
            if x not in pivots:
                pivots[x]=row
                break
            b=pivots[x]
            row={j:t for j in b.keys()|row.keys() if (t:=b[x]*row.get(j,0)-row[x]*b.get(j,0))}
    nullity=n-len(pivots)
    if nullity!=1:
        return nullity,False
    edges={min(i,t) for i,(_,_,t) in enumerate(code)}
    free,=edges-pivots.keys()
    length={free:Fraction(1)}
    for x,r in sorted(pivots.items(),reverse=True):
        length[x]=-sum(c*length[i] for i,c in r.items() if i!=x)/r[x]
        if length[x]<=0:
            return nullity,False
    return nullity,True


if __name__=='__main__':
    stats=Counter()
    good=set()
    for line in sys.stdin:
        assert line.endswith('\n')
        code=tuple(tuple(map(int,d.split(','))) for d in line.split())
        n,ok=test(code)
        stats[n]+=1
        if ok:
            good.add(canonical(*zip(*code)))
    import json
    for code in sorted(good):
        print(json.dumps(code))
    print('by nullity',stats,'unique positive rays',len(good),file=sys.stderr)
