"""Verify exact rational scaled fold guesses for output of link_boxes."""
import sys
from collections import Counter
from pathlib import Path
import json
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'z_universal/strict/growth/sources'))
from cone.fold_cache import scaled,links

totals=Counter()
with open(sys.argv[1]) as f:
    for line in sys.stdin:
        i,n,m=map(int,line.split())
        fans=[]
        for _ in range(n):
            w,*ee=next(sys.stdin).split()
            fans.append((w,list(map(int,ee))))
        j,status,_,_,*c=next(f).split()
        assert i==int(j)
        if status=='1':
            totals['interval']+=1
            continue
        guess=scaled(fans,list(map(float,c)))
        cert=dict(polynomial=[0,1],interval=[-1,1],values=[[round(v*4),4] for v in guess])
        try:
            flats=links.verify(fans,m,cert)
            totals['flat' if flats else 'strict']+=1
        except Exception:
            totals['unknown']+=1
    assert not f.read()
print(totals)
