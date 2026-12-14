"""Five-word search. The integer list only orders the work."""
import argparse, gzip, json, os, shlex, shutil, subprocess, sys
from collections import Counter
from hashlib import sha256
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
FACE=('4444','3366','3636','55555','333')

def call(*args):
    subprocess.run([sys.executable,'-B',*args],check=True)

def canonical(s):
    return min((w+w)[i:i+len(w)] for w in (s,s[::-1]) for i in range(len(w)))

def residual(s):
    defect=360-sum({'3':60,'4':90,'5':108,'6':120}[a] for a in s)
    h,r=divmod(defect-12*s.count('5'),30)
    assert defect>0 and not r and h>=2*(s=='33333')
    return h-2*(s=='33333')

def schedule(rings,equality,strip=False):
    prefix=list(map(int,(HERE/'angular_order.txt').read_text().split()))
    remaining=sorted(set(range(len(rings)))-set(prefix))
    assert sorted(prefix+remaining)==list(range(len(rings)))
    yield 'prefix',prefix+remaining,0,len(prefix)
    def kind(i):return ''.join(s[0] for s in rings[i])
    def key(i):
        return (FACE.index(kind(i)),sum(len(s)==5 for s in rings[i]),
                -sum(len(s)==3 for s in rings[i]),i)
    ids=sorted(remaining,key=key)
    def heads(ids,k):
        n=sum(kind(i)==k for i in ids)
        assert n and all(kind(i)==k for i in ids[:n])
        return n
    def omit(ids,k):
        return [i for i in ids if all(k not in s for s in rings[i])]
    n=heads(ids,'4444')
    assert n>8
    yield 'R-first',ids,0,7
    yield 'R-middle',ids,7,n-1
    stars={canonical(s) for s in rings[ids[n-1]]}
    isolated=[i for i in ids[n-1:] if all('4' not in s or canonical(s) in stars for s in rings[i])]
    assert isolated[0]==ids[n-1]
    if strip:
        # Every surviving R has four distinct 43333 corners. All other
        # vertices have zero residual, hence d=2r. The d=2 strip theorem
        # rules out r=1 for a base with Z. Keep all cases without Z.
        assert stars=={'33334'}
        assert all(residual(s)==s.count('4') for i in isolated for s in rings[i])
        yield 'R-noZ',[i for i in isolated if kind(i)!='3366'],0,1
        yield 'R-high',isolated,0,1
    else:
        yield 'R-last',isolated,0,1
    no_r=omit(ids,'4')
    if equality:
        # Apply the equality theorem only when the base itself contains Z.
        assert all(residual(s)==0 for i in no_r for s in rings[i])
        z=[i for i in no_r if all(canonical(s)!='3356' for s in rings[i])]
    else:z=no_r
    yield 'Z',z,0,heads(z,'3366')
    other=[i for i in no_r if kind(i)!='3366']
    yield 'A',other,0,heads(other,'3636')
    plain=omit(other,'6')
    assert all(kind(i) in ('333','55555') for i in plain)
    yield 'PT',plain,0,len(plain)

def table_data(work,rings):
    rows=(work/'table').read_text().splitlines()
    nw,n=map(int,rows[0].split())
    a=nw+3
    groups=[[] for _ in rings]
    for line in rows[a:a+n]:
        i,tail=line.split(' ',1)
        groups[int(i)].append(tail)
    assert all(groups)
    def build(ids):
        entries=[str(j)+' '+tail for j,i in enumerate(ids) for tail in groups[i]]
        return ('\n'.join([f'{nw} {len(entries)}',*rows[1:a],*entries,*rows[a+n:]])+'\n').encode()
    assert build(range(len(rings)))==(work/'table').read_bytes()
    return build

def digest(b):return sha256(b).hexdigest()

def check(folder,lo,end,table,work,minimum=0):
    # Check job ledger, output multiplicity and least-collar convention.
    from angular_reconcile import owner
    report=json.loads((folder/'run.stats').read_text())
    assert not report['timed_out'] and report['open_roots']==0
    assert report['started_roots']==report['roots']==end-lo
    ledger={}
    for line in (folder/'run.log').read_text().splitlines():
        i,n,k,done,sec,live,missed,weighted,bad=line.split()
        assert (int(done),int(live),int(missed))==(1,8192-(1<<minimum),0)
        assert int(n)>0 and int(n)>=int(k)>=0
        assert int(n)<=int(weighted)<=13*int(n)
        assert int(i)==lo+len(ledger)
        ledger[int(i)]=int(n),int(k)
    assert len(ledger)==end-lo
    assert sum(n for n,_ in ledger.values())==report['nodes']
    assert sum(k for _,k in ledger.values())==report['closed']
    directed,first={},{}
    lines=table.splitlines()
    nw,n=map(int,lines[0].split())
    for line in lines[nw+3:nw+3+n]:
        j,z,m,*tail=map(int,line.split())
        assert len(tail)==2*m+2 and tail[-2:]==[1,1]
        key=tuple(tail[:-2:2])
        assert directed.setdefault(key,j)==j
        first.setdefault(j,key)
    with (folder/'closed.maps').open('rb') as f:
        counts=Counter(owner(line,directed,first) for line in f)
    assert counts==Counter({j:k for j,(_,k) in ledger.items()})
    if (folder/'hashes').exists():
        sums={k:v for v,k in map(str.split,(folder/'hashes').read_text().splitlines())}
        assert set(sums)=={'table','pins','parallel.cpp',*(p.name for p in work.glob('*.hpp'))}
        for k,v in sums.items():
            assert digest(table if k=='table' else (work/k).read_bytes())==v
    return dict(minimum_d=minimum,roots=end-lo,nodes=report['nodes'],closed=report['closed'],
                table_sha256=digest(table),workers=report['workers'],wall_seconds=report['wall_seconds'])

def symmetric_worker(work,rings,ids):
    from angular_square import patch
    assert rings[ids[0]]==['43333']*4
    assert not any(rings[i][0][0]=='4' for i in ids[1:])
    dst=work/'symmetric'
    dst.mkdir(exist_ok=True)
    for src in [*work.glob('*.hpp'),work/'parallel.cpp',work/'pins']:
        if src.name=='worker.hpp':(dst/src.name).write_text(patch(src.read_text()))
        else:shutil.copyfile(src,dst/src.name)
    subprocess.run([*shlex.split(os.getenv('CXX','c++')),'-std=c++20','-O3','parallel.cpp','-o','search'],cwd=dst,check=True)
    return dst


def search(a):
    work=a.work
    if not a.prepared:call(HERE/'angular_build.py',work)
    data=work/'menu.json'
    words,rings,info=json.loads(data.read_text())
    assert len(rings)==info['roots']
    build=table_data(work,rings)
    dst=a.out/'search'
    dst.mkdir(exist_ok=True,parents=True)
    shutil.copyfile(data,dst/'menu.json')
    groups={}
    paths=[]
    for name,ids,lo,end in schedule(rings,a.equality,a.strip):
        minimum=4 if name=='R-high' else 0
        folder=a.jobs/name
        table=build(ids)
        runner=symmetric_worker(work,rings,ids) if name in ('R-last','R-high') and a.symmetry else work
        if not a.collect:
            folder.mkdir(exist_ok=True,parents=True)
            (folder/'table').write_bytes(table)
            shutil.copyfile(work/'pins',folder/'pins')
            env=dict(os.environ,Z_TIMING_LOG='progress')
            for k in ('CAP','FIVE_FREE'):env.pop(k,None)
            with (folder/'run.log').open('w') as f,(folder/'run.stats').open('w') as g:
                subprocess.run([runner/'search','table',str(lo),str(end-1),str(minimum),'closed.maps',str(a.workers)],
                               cwd=folder,env=env,check=True,stdout=f,stderr=g)
        assert (folder/'table').read_bytes()==table
        assert (folder/'pins').read_bytes()==(work/'pins').read_bytes()
        groups[name]=rec=check(folder,lo,end,table,runner,minimum)
        print(name,rec,flush=True)
        paths.append(folder/'closed.maps')
        dest=dst/name
        dest.mkdir(exist_ok=True)
        for filename in ('run.log','run.stats','hashes'):
            if (folder/filename).exists():shutil.copyfile(folder/filename,dest/filename)
        (dest/'ids.json').write_text(json.dumps(dict(menu=ids,first=lo,end=end))+'\n')
        (dest/'closed.maps.gz').write_bytes(gzip.compress(paths[-1].read_bytes(),mtime=0))
    call(HERE.parent/'b_universal/five/decode.py',data,dst/'raw.json.gz',*paths,'--workers',str(a.workers))
    report=dict(equality=a.equality,strip=a.strip,symmetry=a.symmetry,collars=len(rings),groups=groups,
                nodes=sum(r['nodes'] for r in groups.values()),rooted=sum(r['closed'] for r in groups.values()),
                unrooted=len(json.loads(gzip.decompress((dst/'raw.json.gz').read_bytes()))),open_roots=0)
    (dst/'coverage.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report['nodes'],'nodes,',report['unrooted'],'unrooted',flush=True)

def archive(a):
    """Check the stored job scopes and decode the complete emitted stream again.
    A replay audits the evidence. Regeneration reruns the actual tree traversal.
    """
    from tempfile import TemporaryDirectory
    from angular import load_maps
    work=a.work
    if not a.prepared:call(HERE/'angular_build.py',work)
    dst=a.out/'search'
    assert (dst/'menu.json').read_bytes()==(work/'menu.json').read_bytes()
    _,rings,_=json.loads((work/'menu.json').read_text())
    table=table_data(work,rings)
    report=json.loads((dst/'coverage.json').read_text())
    assert report['collars']==len(rings) and report['open_roots']==0
    groups={}
    with TemporaryDirectory() as path:
        temp=Path(path)
        paths=[]
        for name,ids,lo,end in schedule(rings,report['equality'],report['strip']):
            src=dst/name
            assert json.loads((src/'ids.json').read_text())==dict(menu=ids,first=lo,end=end)
            runner=symmetric_worker(work,rings,ids) if name in ('R-last','R-high') and report['symmetry'] else work
            folder=temp/name
            folder.mkdir()
            for k in ('run.log','run.stats','hashes'):
                if (src/k).exists():shutil.copyfile(src/k,folder/k)
            stream=folder/'closed.maps'
            stream.write_bytes(gzip.decompress((src/'closed.maps.gz').read_bytes()))
            groups[name]=check(folder,lo,end,table(ids),runner,4 if name=='R-high' else 0)
            paths.append(stream)
        assert groups==report['groups']
        assert report['nodes']==sum(r['nodes'] for r in groups.values())
        assert report['rooted']==sum(r['closed'] for r in groups.values())
        call(HERE.parent/'b_universal/five/decode.py',dst/'menu.json',temp/'raw.json.gz',*paths,'--workers',str(a.workers))
        raw=load_maps(temp/'raw.json.gz')
        assert len(raw)==report['unrooted'] and raw==load_maps(dst/'raw.json.gz')


def finish(a):
    from angular import load_maps,summary
    from angular_unit import certify
    out=a.out
    w=['--workers',str(a.workers)]
    folder=out/'search'
    if a.replay:call(HERE/'angular_sieve.py',folder,*w,'--verify')
    else:call(HERE/'angular_sieve.py',folder,*w)
    target=out/'recognition'
    call(HERE/'angular_select.py',target,folder,*w)
    pending=load_maps(target/'unresolved.json.gz')
    certify(pending,target,a.replay)
    call(HERE/'angular_lift.py',target,out,*w)
    call(HERE/'angular_summary.py',out)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers',type=int,default=8)
    p.add_argument('--out',type=Path,default=ROOT/'output/z-universal/angular-fresh-complete')
    p.add_argument('--work',type=Path,default=ROOT/'tmp/z-angular/full-worker')
    p.add_argument('--jobs',type=Path)
    p.add_argument('--prepared',action='store_true',help='angular_build already generated the menu and worker')
    p.add_argument('--collect',action='store_true',help='check and collect completed job directories')
    p.add_argument('--strip',action='store_true',help='use the d=2 rectangle theorem')
    p.add_argument('--symmetry',action='store_true',help='use the least adjacent collar tuple at the final rectangle')
    p.add_argument('--equality',action='store_true',help='use the equality lemma in the rectangle-free branch')
    p.add_argument('--replay',action='store_true',help='verify saved geometry and repeat development on a copy')
    p.add_argument('--search-only',action='store_true')
    a=p.parse_args()
    a.out,a.work=a.out.resolve(),a.work.resolve()
    a.jobs=(a.jobs or a.work/'jobs').resolve()
    if a.workers<1:p.error('positive worker count required')
    if a.replay:archive(a)
    else:search(a)
    if not a.search_only:finish(a)
