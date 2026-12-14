"""Exact fold transitions. Unknown outputs may be forgotten."""
import json,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import fusion
from fold_test import c,tri,across,REAL

def write(folder):
    words=[tuple(map(int,s)) for s in json.loads((folder/'menu.json').read_text())[0]]
    vals=[None]
    def index(y):
        return next((i for i in range(1,len(vals)) if vals[i]==y),0)
    def add(y):
        j=index(y)
        if not j:vals.append(y);j=len(vals)-1
        return j
    base=[add(tri(*s)) if len(s)==3 else 0 for s in words]
    pins=[0,0,0]+[add(tri(6,k,6)) for k in (3,4,5)]+[add(tri(6,6,5))]
    def trans(s,y):
        z=list(map(c,s))
        values=across(*z,y)
        if values is None:return None
        for j,a in enumerate(z):
            b=z[(j+1)%4]
            if REAL.cmp((1-a*a)*(1-b*b)-values[j]**2,0)<=0:return None
        return values
    # Keep only a finite dictionary. All coefficients are algebraic.
    size=len(vals)-1
    for s in words:
        if len(s)==4 and 5 in s and 4 not in s:
            for v in vals[1:1+size]:
                for y in trans(s,v) or ():add(y)
    print('values',len(vals),flush=True)
    with (folder/'pins').open('w') as f:
        print(len(words),len(vals),file=f)
        print(*base,file=f)
        print(*pins,file=f)
        for i,s in enumerate(words):
            if len(s)!=4:continue
            for k,y in enumerate(vals[1:],1):
                v=trans(s,y)
                print(i,k,*([index(z) for z in v] if v else [-1]*4),file=f)
if __name__=='__main__':write(Path(sys.argv[1]))

