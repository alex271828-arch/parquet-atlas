"""Complete one-ring domains from the angle alphabet, with B and H first."""
from pathlib import Path
import json,sys
from itertools import product
from collections import Counter
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'five'))
from build import reduced,angular_rings,diagram,pack,write_table,charge
import collars
def admissible(k,r):
    if not reduced(k,r):return False
    for a,b in zip(r,r[1:]+r[:1]):
        if a[0]==b[0]==a[1]==b[-1]==120:return False
    return True
def menu(t):
    collars.WORDS.update(B=(60,120,120,120,120),H=(120,)*6)
    stars=tuple(v for n in (3,4,5) for v in product((60,90,108,120),repeat=n)
                if 2*max(v)<sum(v)<360)
    rings=[]
    count=Counter()
    for k,r in angular_rings('PRTAZBH',stars):
        if admissible(k,r):
            rings.append(r)
            count[k]+=1
    print('raw',count,flush=True)
    domains,tr=diagram(rings,128,0)
    rows=pack(domains)
    def order(r):
        w=r['fans']
        return (int(not(len(w)>=5 and w[0][0]!='5')),-len(w),-sum(map(charge,w)),sum(map(len,w)),tuple(w))
    rows.sort(key=order)
    nr=sum(order(r)[0]==0 for r in rows)
    print('menu',len(rows),nr,Counter(''.join(x[0]for x in r['fans'])for r in rows),flush=True)
    job=dict(inventory=dict(Z=2,P=10),histogram=(4,0,0),rows=rows,roots=nr)
    words,roots=write_table(t/'table',[job],128,128)
    assert len(roots)==nr
    (t/'menu.json').write_text(json.dumps([words,[r['fans'] for r in roots],dict(stars=len(stars),raw=len(rings),retained=len(rows),roots=nr)]))
if __name__=='__main__':menu(Path(sys.argv[1]))

