"""Propagate successive contact-fold bounds around a combinatorial orbit, without imposing symmetric geometry."""
from argparse import ArgumentParser
from collections import deque
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib, json, os, subprocess, sys, time

HERE=Path(__file__).resolve().parent
V14=HERE.parents[1]
STRIP=HERE.parent/'C37-strip'
sys.path.insert(0,str(V14))
from planner import topology


def rotation(fs,model,frame=False):
    faces,stars,edges=topology(fs)
    arc={(a,f[(j+1)%len(f)]):f for f in faces for j,a in enumerate(f)}
    def matching(before,after):
        queue=deque([(before,after)]);assigned={};checked=set()
        while queue:
            (a,b),(x,y)=queue.popleft()
            if (a,b) in checked:continue
            checked.add((a,b))
            left,right=arc[a,b],arc[x,y]
            if len(left)!=len(right):return None
            ai,xi=left.index(a),right.index(x);left=left[ai:]+left[:ai];right=right[xi:]+right[:xi]
            for j,(p,q) in enumerate(zip(left,right)):
                if assigned.get(p,q)!=q:return None
                assigned[p]=q
                queue.append(((left[(j+1)%len(left)],p),(right[(j+1)%len(right)],q)))
        if set(assigned)!=set(stars) or len(set(assigned.values()))!=len(stars):return None
        return assigned
    native={int(a):i for a,i in model['labels'].items()};actual={i:a for a,i in native.items()}
    A,B=actual[8],actual[29];neighbor=actual[16]
    def canonical(face):
        face=tuple(face)
        return min(face[i:]+face[:i] for i in range(len(face)))
    oriented={canonical(f) for f in faces}
    proposals=[]
    for k in stars:
        if (B,k) not in arc:continue
        sigma=matching((A,neighbor),(B,k))
        if sigma is None:continue
        walk=[A];v=sigma[A]
        while v not in walk:walk.append(v);v=sigma[v]
        if len(walk)<3 or v!=A:continue
        if {canonical([sigma[j] for j in f]) for f in faces}!=oriented:continue
        def closes(vertex):
            next_vertex=vertex
            for _ in walk:next_vertex=sigma[next_vertex]
            return vertex==next_vertex
        if not all(closes(vertex) for vertex in stars):continue
        idx=[native[v] for v,_,_ in stars[B]]
        opposite=(idx.index(native[k])-idx.index(24))%2==0
        transported=[native[sigma[actual[v]]] for v in (9,16,8,10)]
        proposals.append((walk,'cj' if opposite else 'ci',native[k],transported))
    if not proposals:raise ValueError('No closed automorphism orbit for this directed strip.')
    best=min(proposals,key=lambda row:(len(row[0]),row))
    return best if frame else best[:3]


def compile_probe(tmp,cosine):
    text=(STRIP/'cover.cpp').read_text().split('int main(int argc,')[0]
    marker='S si=clamp(-C(2)*K*sj/den,-1,1);'
    assert text.count(marker)==1
    text=text.replace('void geometry(S u', 'I outgoing_cos;\nvoid geometry(S u')
    text=text.replace(marker,marker+'\n if(finite('+cosine+'))outgoing_cos=I('+cosine+');')
    src=tmp/'orbit.cpp'
    src.write_text('#include <iomanip>\n'+text+(HERE/'orbit_tail.cpp').read_text())
    exe=tmp/'orbit'
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-ffp-contract=off','-fno-fast-math','-I',str(STRIP),'-I',str(V14.parent/'regular-face-staged-runner-adaptive-v7/native'),str(src),'-o',str(exe)],check=True)
    return exe


def bins(lo,hi,n):
    # Arithmetic exact for dyadic bin boundaries. Decimal round-trip gives
    # the original outward-rounded native endpoints (17 significant digits).
    # Bisect on exact dyadic boundaries, including BOTH bins at each shared edge.
    from bisect import bisect_left,bisect_right
    l=max(0,bisect_left(n,lo)-1);h=min(len(n)-2,bisect_right(n,hi)-1)
    return (l,h)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('pending',type=Path)
    parser.add_argument('--bins',type=int,default=256)
    parser.add_argument('--save',type=Path)
    args=parser.parse_args()
    if args.bins<2 or args.bins&(args.bins-1):parser.error('--bins must be a power of two')
    t=time.monotonic()
    model=json.loads((STRIP/'model.json').read_text())
    fs=json.loads((V14/'runs/C37/input.json').read_text())['faces']
    walk,which,ray=rotation(fs,model)
    stats=json.loads(args.pending.with_suffix('.json').read_text())
    source=args.pending.read_bytes()
    fingerprint=hashlib.sha256(source).hexdigest()
    original=source.decode().splitlines()
    count=stats['pending'] if 'pending' in stats else stats['retained']
    if count!=len(original):raise ValueError('Frontier count differs from its completion journal')
    if stats.get('frontier_sha256',fingerprint)!=fingerprint:raise ValueError('Frontier digest differs from its journal')
    with TemporaryDirectory() as tmp:
        tmp=Path(tmp);exe=compile_probe(tmp,which)
        result=tmp/'bounds'
        subprocess.run([exe,args.pending,result],check=True)
        bounds=result.read_text().splitlines()
    assert len(original)==len(bounds)
    n=args.bins;cuts=[-1+2*i/n for i in range(n+1)]
    ranges=[];adj=[0]*n
    for line in bounds:
        cleared,lo,hi,blo,bhi=line.split()
        if int(cleared) or float(blo)>float(bhi):ranges.append(None);continue
        a,b=bins(float(lo),float(hi),cuts);c,d=bins(float(blo),float(bhi),cuts)
        output=((1<<(d-c+1))-1)<<c
        ranges.append((a,b,c,d))
        for j in range(a,b+1):adj[j]|=output
    def image(mask,mat):
        out=0
        while mask:
            bit=mask&-mask;mask-=bit;out|=mat[bit.bit_length()-1]
        return out
    paths=adj
    for _ in range(len(walk)-2):paths=[image(m,adj) for m in paths]
    # The direct edge must return in exactly orbit-length minus one further steps.
    keep=[]
    for j,row in enumerate(ranges):
        if row is None:continue
        a,b,c,d=row;back=image(((1<<(d-c+1))-1)<<c,paths)
        if back&(((1<<(b-a+1))-1)<<a):keep.append(j)
    rec=dict(input=str(args.pending),input_sha256=fingerprint,cells=len(original),cycle=walk,target_native_ray=ray,outgoing=which,bins=n,sheet_excluded=ranges.count(None),cycle_excluded=len(original)-ranges.count(None)-len(keep),retained=len(keep),seconds=time.monotonic()-t)
    if args.save:
        data=''.join(original[k]+'\n' for k in keep).encode()
        args.save.write_bytes(data);rec['frontier_sha256']=hashlib.sha256(data).hexdigest()
        args.save.with_suffix('.json').write_text(json.dumps(rec,indent=2)+'\n')
    print(json.dumps(rec,indent=2))

if __name__=='__main__':main()
