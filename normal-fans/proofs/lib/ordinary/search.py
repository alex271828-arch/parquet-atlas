"""Portable, restartable disk growth. Use inside a prepared job directory."""
import argparse, collections, concurrent.futures as futures, gzip, hashlib, json
import os, sqlite3, subprocess, sys, threading, time, zlib
from pathlib import Path

def digest(folder):
    h=hashlib.sha256()
    for p in sorted(folder.iterdir()):
        if p.suffix in ('.cpp','.hpp','.py') or p.name in ('words','job.json'):
            h.update(p.name.encode()+b'\0'+hashlib.sha256(p.read_bytes()).digest())
    return h.hexdigest()

def write(p,x):
    tmp=p.with_suffix('.tmp')
    tmp.write_text(json.dumps(x,indent=2)+'\n')
    os.replace(tmp,p)

def database(folder, create=False):
    path=folder/'prefix.sqlite'
    if not create and not path.is_file():raise FileNotFoundError(path)
    db=sqlite3.connect(path)
    if create:
        db.execute("PRAGMA journal_mode=WAL")
        db.execute("PRAGMA synchronous=NORMAL")
        db.execute('CREATE TABLE IF NOT EXISTS meta(code TEXT PRIMARY KEY)')
        db.execute('CREATE TABLE IF NOT EXISTS ledger(root TEXT,path TEXT,quota INT,stats TEXT,children TEXT,records BLOB,UNIQUE(root,path))')
        if not db.execute('SELECT count(*) FROM meta').fetchone()[0]:
            db.execute('INSERT INTO meta VALUES(?)',(digest(folder),))
        db.commit()
    if db.execute('SELECT code FROM meta').fetchall()!=[(digest(folder),)]:
        raise ValueError('Growth sources or settings changed. Use a new job directory.')
    return db

def rows(payload):
    return zlib.decompress(payload) if payload else b''

def audit(db,job,deep=False):
    pending=dict.fromkeys((r,'') for r in job['roots'])
    states=records=jobs=0
    for r,p,q,s,k,blob in db.execute('SELECT * FROM ledger ORDER BY rowid'):
        stats=json.loads(s)
        children=json.loads(k)
        del pending[r,p]
        assert 0<stats[0]<=q and stats[-1]==len(children) and (not children or stats[0]==q)
        assert len(p)%2==0 and all(48<=ord(t)<112 for t in p)
        order=sorted(children)
        assert all(not b.startswith(a) for a,b in zip(order,order[1:]))
        for t in children:
            assert len(t)>len(p) and t.startswith(p) and (r,t) not in pending
            pending[r,t]=None
        if deep:assert rows(blob).count(b'\n')==stats[2]
        states+=stats[0]; records+=stats[2]; jobs+=1
    return collections.deque(pending),dict(states=states,rooted=records,jobs=jobs)

def request(line,q):
    stats_sep=line.rpartition(b'= ')
    assert stats_sep[1]
    stats=list(map(int,stats_sep[2].split()))
    data=stats_sep[0]
    entries=[]; children=[]
    i=0
    while i<len(data):
        if data[i]==33:
            j=data.index(b' ; ',i)
            row=data[i+1:j]
            assert row.count(b' ')==3*int(row.partition(b' ')[0])
            entries.append(row+b'\n'); i=j+3
        else:
            assert data[i]==43
            j=data.index(b' ',i)
            children.append(data[i+1:j].decode('ascii')); i=j+1
    assert len(children)==stats[-1] and len(entries)==stats[2] and 0<stats[0]<=q
    return stats,children,zlib.compress(b''.join(entries),1) if entries else b''

def build(folder,name):
    exe=(folder/name).resolve()
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++20','-O3',name+'.cpp','-o',str(exe)],cwd=folder,check=True)
    return exe

def collect(folder,db,stats):
    exe=build(folder,'dedup')
    tmp=folder/'distinct.tmp'
    with tmp.open('wb') as out,subprocess.Popen([exe],stdin=subprocess.PIPE,stdout=out) as proc:
        for blob, in db.execute('SELECT records FROM ledger WHERE length(records)>0 ORDER BY rowid'):
            proc.stdin.write(rows(blob))
        proc.stdin.close()
        if proc.wait():raise ValueError('canonical traversal failed')
    fingerprint=hashlib.sha256()
    rooted=unique=0
    with tmp.open('rb') as raw,gzip.open(folder/'distinct.gz','wb',compresslevel=2) as target:
        for line in raw:
            fingerprint.update(line); target.write(line)
            rooted+=int(line.partition(b' ')[0]); unique+=1
    assert rooted==stats['rooted']
    tmp.unlink()
    return dict(distinct=unique,sha256=fingerprint.hexdigest())

def run(folder,jobs,chunk,seconds=0,max_jobs=0):
    folder=folder.resolve()
    job=json.loads((folder/'job.json').read_text())
    db=database(folder,True)
    queue,total=audit(db,job)
    if not queue and (folder/'done.json').exists():
        db.close()
        return True
    exe=build(folder,'grow')
    pre=(folder/'words').read_bytes()+b'\n'
    local=threading.local(); workers=[]
    def take(r,p,q):
        if not hasattr(local,'proc'):
            local.proc=subprocess.Popen([exe],stdin=subprocess.PIPE,stdout=subprocess.PIPE,cwd=folder)
            workers.append(local.proc)
            local.proc.stdin.write(pre)
        a=local.proc
        a.stdin.write(f'{r} x{p} {q}\n'.encode());a.stdin.flush()
        line=a.stdout.readline()
        if not line:raise RuntimeError(f'growth worker stopped in {r} {p!r}')
        return request(line,q)
    start=time.monotonic(); last=start
    n=0
    active={}
    def report():
        progress=dict(**total,pending=len(queue)+len(active),session_seconds=round(time.monotonic()-start,2))
        print(job['name'],json.dumps(progress),flush=True)
        write(folder/'progress.json',progress)
    try:
        with futures.ThreadPoolExecutor(jobs) as pool:
            while active or queue:
                while queue and len(active)<jobs:
                    if seconds and time.monotonic()-start>=seconds:break
                    if max_jobs and n>=max_jobs:break
                    if (folder/'PAUSE').exists():break
                    r,p=queue.popleft(); q=chunk if p else min(chunk,500)
                    active[pool.submit(take,r,p,q)]=(r,p,q); n+=1
                if not active:break
                ready,_=futures.wait(active,return_when=futures.FIRST_COMPLETED)
                with db:
                    for f in ready:
                        r,p,q=active.pop(f)
                        stats,kids,data=f.result()
                        db.execute('INSERT INTO ledger VALUES(?,?,?,?,?,?)',(r,p,q,json.dumps(stats),json.dumps(kids),data))
                        queue.extend((r,t) for t in kids)
                        total['states']+=stats[0]; total['rooted']+=stats[2]; total['jobs']+=1
                if time.monotonic()-last>12:
                    report(); last=time.monotonic()
    finally:
        for a in workers:
            if a.poll() is None:a.stdin.close()
        for a in workers:
            if a.wait()!=0:raise RuntimeError(f'growth worker failed {a.returncode}')
    report()
    todo,stats=audit(db,job,True)
    assert stats==total and set(todo)==set(queue)
    if not todo:
        distinct=collect(folder,db,stats)
        write(folder/'done.json',dict(job=job,code=digest(folder),**stats,**distinct))
    db.close()
    return not todo

if __name__=='__main__':
    assert __debug__
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('-j','--jobs',type=int,default=1)
    ap.add_argument('--chunk',type=int,default=12000)
    ap.add_argument('--seconds',type=float,default=0)
    ap.add_argument('--max-jobs',type=int,default=0)
    a=ap.parse_args()
    if min(a.jobs,a.chunk)<1 or min(a.max_jobs,a.seconds)<0:ap.error('invalid limits')
    sys.exit(0 if run(Path.cwd(),a.jobs,a.chunk,a.seconds,a.max_jobs) else 2)
