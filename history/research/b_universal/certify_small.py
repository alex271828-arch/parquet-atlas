"""Fresh strict link and metric certificates on labels 3..6."""
import argparse,gzip,json,subprocess,os,time,shlex,sys,tempfile
from pathlib import Path
from collections import Counter
from multiprocessing import get_context
from census import CoreTopology,load_maps,dump_maps,summary,phase,marks
from length_test import matrix,feasible,GROWTH
from wheels import fingerprint
sys.path.insert(0,str(GROWTH))
from cone.star_cache import StarCache
import pentagon_links as links
from flint import fmpq,fmpq_poly

def fans_of(t):
    ids={d:j for j,d in enumerate(d for d in range(len(t.twin)) if d<t.twin[d])}
    fans=[(''.join(str(t.label[d]) for d in s[1:]+s[:1]),
            [ids[min(d,t.twin[d])] for d in s]) for s in t.stars]
    return fans,len(ids)

def check_metric(t,cert,fans,n):
    assert not links.verify(fans,n,cert)
    cols,slots=matrix(t)
    forbid=set()
    if slots:
        h=fmpq_poly(cert['polynomial'])
        c,*y=[fmpq_poly(v[:-1])/fmpq(v[-1]) for v in cert['values']]
        assert len(y)==n
        for s,(_,rays) in zip(t.stars,fans):
            if s[0] in slots:
                # y=(3+sqrt(5))/8=(2-c)/4, c=(1-sqrt(5))/2
                if any((4*y[j]-2+c)%h for j in rays):forbid.add(slots[s[0]])
    old=set(range(n))
    for plus,zero in marks(t):
        if feasible(cols,old|{slots[i] for i in plus},forbid|{slots[i] for i in zero}):
            return True
    return False

def work(code):
    t=CoreTopology(code)
    fans,n=fans_of(t)
    try:
        guess=cache.predict(fans,n)
        if guess is None:
            data=f'1 {len(fans)} {n}\n'+''.join(w+' '+' '.join(map(str,q))+'\n' for w,q in fans)
            row=subprocess.check_output([BIN],input=data,text=True).split()
            if row[1]=='1':return 'excluded',int(row[2])
            assert row[1]=='0' and len(row)==4+n
            guess=cache.solve(fans,list(map(float,row[4:])))
        cert,flat=guess
        if flat:return 'flat',cert
        return ('strict' if check_metric(t,cert,fans,n) else 'no metric'),cert
    except Exception as exc:
        return 'unknown',repr(exc)

def run(a):
    global cache,BIN
    cache=StarCache()
    phase.install()
    codes=sorted(c for c in load_maps(a.input) if max(k for k,d,e in c)<=6)
    start=time.monotonic()
    counts=Counter()
    kept=set()
    out=a.out
    out.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory() as tmp:
        BIN=Path(tmp)/'solve'
        subprocess.run([*shlex.split(os.environ.get('CXX','c++')),'-std=c++20','-O3','-DZ_LINK_DEPTH=200',GROWTH/'link_boxes.cpp','-o',BIN],check=True)
        with get_context('fork').Pool(a.workers) as pool,gzip.open(out/'proofs.jsonl.gz','wt') as f:
            for i,(code,(s,v)) in enumerate(zip(codes,pool.imap(work,codes,chunksize=60)),1):
                counts[s]+=1
                if s=='strict':kept.add(code)
                print(json.dumps([fingerprint(code),s,v],separators=(',',':')),file=f)
                if i%300==0:print(i,counts,round(time.monotonic()-start,2),flush=True)
    dump_maps(out/'certified.json.gz',kept)
    summary(out/'certified.json',dict(input=len(codes),outcomes=counts))
    if counts['unknown']:raise RuntimeError('unresolved certificates')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--workers',type=int,default=4)
    if not __debug__:raise RuntimeError('enable assertions')
    run(p.parse_args())
