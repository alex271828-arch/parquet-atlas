"""Move the last three H collars after the B starts, keeping all domains."""
from pathlib import Path
import json,sys
def change(work):
    words,starts,info=json.loads((work/'menu.json').read_text())
    h=sum(len(s)==6 for s in starts)
    n=len(starts)
    k=h-3
    assert all(len(s)==6 for s in starts[:h]) and all(len(s)==5 for s in starts[h:])
    order=[*range(k),*range(h,n),*range(k,h)]
    perm={x:i for i,x in enumerate(order)}
    out=work/'ordered'
    out.mkdir(exist_ok=True)
    (out/'menu.json').write_text(json.dumps([words,[starts[i] for i in order],info]))
    lines=(work/'table').read_text().splitlines()
    nw,nt=map(int,lines[0].split())
    a=nw+3
    def key(s):
        j,r=s.split(' ',1)
        return perm.get(int(j),int(j)),r
    changed=sorted(map(key,lines[a:a+nt]),key=lambda x:x[0])
    lines[a:a+nt]=[str(i)+' '+r for i,r in changed]
    (out/'table').write_text('\n'.join(lines)+'\n')
    tail=[str(i-n+3)+' '+r for i,r in changed if i>=n-3]
    (out/'remainder').write_text('\n'.join([f'{nw} {len(tail)}',*lines[1:a],*tail,*lines[a+nt:]])+'\n')
    print(n-3, starts[k:h])
if __name__=='__main__':change(Path(sys.argv[1]))
