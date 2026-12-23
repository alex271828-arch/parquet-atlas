"""Out-of-order worker receipts, ordered atomic stage publication and resumable scans."""
from collections import Counter
from contextlib import ExitStack
import hashlib
import json
import os
import sqlite3
import time
from catalogue import sha, save
from engine import STAGES, jobs, encode, unpack, process, replay_batch, prewarm

CHUNK = dict(F=32, FE=1, FDE=1)


def init(db, config):
    db.executescript("""
        PRAGMA journal_mode=WAL;
        PRAGMA synchronous=NORMAL;
        PRAGMA cache_size=-65536;
        CREATE TABLE config(json TEXT NOT NULL);
        CREATE TABLE stages(stage TEXT PRIMARY KEY, total INTEGER, done INTEGER DEFAULT 0,
             kept INTEGER DEFAULT 0, elapsed REAL DEFAULT 0, sha TEXT, proof_sha TEXT);
        CREATE TABLE decisions(stage TEXT, ordinal INTEGER, id BLOB, pos INTEGER, excluded INTEGER,
             reason TEXT, proof BLOB, PRIMARY KEY(stage,ordinal), UNIQUE(stage,id)) WITHOUT ROWID;
        CREATE TABLE chunks(stage TEXT, first INTEGER, stop INTEGER, end_offset INTEGER, producer TEXT,
             PRIMARY KEY(stage,first)) WITHOUT ROWID;
    """)
    with db:
        db.execute('INSERT INTO config VALUES(?)',(encode(config),))


def settings(db):
    return json.loads(db.execute('SELECT json FROM config').fetchone()[0])


def status(db):
    cfg=settings(db)
    return dict(run_id=cfg['run_id'], pass_number=cfg['source']['pass_number'],
                census_run_id=cfg['source']['run_id'], stages={
        stage: dict(parents=total, processed=done, retained=kept, excluded=done-kept,
                    published=bool(sha), sha256=sha, decisions_sha256=proof,
                    seconds=round(elapsed,3), maps_per_second=round(done/elapsed,2) if elapsed else None)
        for stage,total,done,kept,elapsed,sha,proof in db.execute('SELECT * FROM stages')})


def catalogue(out,n,stage):
    return out/f'{n}{stage}.jsonl'


def parent(folder,out,n,stage):
    if stage=='F':
        return folder/'candidates.jsonl'
    return catalogue(out,n,STAGES[STAGES.index(stage)-1])


def parent_tasks(db, stage, n, source, count, options):
    # Resume directly across committed spans. In-flight spans at interruption
    # are absent and get recomputed, independent of worker completion order.
    with source.open('rb') as stream:
        first=1
        while first<=count:
            prior=db.execute('SELECT stop,end_offset FROM chunks WHERE stage=? AND first=?',(stage,first)).fetchone()
            if prior:
                stop,end=prior
                if not first<stop<=count+1 or end<=stream.tell():
                    raise ValueError('Invalid chunk boundary')
                first=stop
                stream.seek(end)
                continue
            offset=stream.tell()
            # Large records tend to occur consecutively. Send those one at
            # a time to avoid putting a whole family on the same worker.
            lines=[]
            for _ in range(min(CHUNK[stage],count-first+1)):
                line=stream.readline()
                if len(line)>=1200:
                    if lines:
                        stream.seek(-len(line),1)
                    else:
                        lines.append(line)
                    break
                lines.append(line)
            if not lines[-1]:
                raise ValueError('Truncated parent catalogue')
            yield stage,n,options,first,offset,lines
            first+=len(lines)
        if stream.read(1):
            raise ValueError('Unexpected additional parent rows')


def scan(db,stage,n,source,options,workers,info,cluster=None):
    total,done,kept,previous=info
    clock=last=logged=time.monotonic()
    saved=0
    def commit():
        with db:
            db.execute('UPDATE stages SET done=?,kept=?,elapsed=? WHERE stage=?',
                       (done,kept,previous+time.monotonic()-clock,stage))
    tasks=parent_tasks(db,stage,n,source,total,options)
    batches = (cluster.dispatch(tasks) if cluster is not None else
               ((*result,'local') for result in jobs(process,tasks,workers)))
    for first,end,rows,producer in batches:
        try:
            db.executemany('INSERT INTO decisions VALUES(?,?,?,?,?,?,?)',rows)
        except sqlite3.IntegrityError as exc:
            raise ValueError(f'Duplicate row or candidate ID near parent {first}') from exc
        stop=first+len(rows)
        db.execute('INSERT INTO chunks VALUES(?,?,?,?,?)',(stage,first,stop,end,producer))
        done+=len(rows)
        kept+=sum(1-row[4] for row in rows)
        saved+=len(rows)
        now=time.monotonic()
        if saved>=512 or now-last>=1:
            commit()
            saved=0
            last=now
        if now-logged>=15:
            rate = done/(previous+now-clock)
            print(f'{n}{stage}  {done:,}/{total:,}  kept {kept:,}  {rate:.2f} maps/s'
                  f'  estimated {(total-done)/rate/3600:.2f} h left in this stage')
            logged=now
    if done!=total:
        raise ValueError('Unfinished batch population')
    commit()


def publish(db,source,path,n,stage,parent_sha,verify=False):
    """Account for every parent in order, hash every decision and keep original labels."""
    total,done,kept,sha_out,sha_proofs=db.execute(
        'SELECT total,done,kept,sha,proof_sha FROM stages WHERE stage=?',(stage,)).fetchone()
    if total!=done or (verify and not sha_out):
        raise ValueError(f'Incomplete stage {n}{stage}')
    records=iter(db.execute('SELECT ordinal,id,pos,excluded,reason,proof FROM decisions WHERE stage=? ORDER BY ordinal',(stage,)))
    original,output,proofs=(hashlib.sha256() for _ in range(3))
    counts=Counter()
    tmp=path.with_suffix('.jsonl.tmp')
    pos=seen=survived=0
    with ExitStack() as stack:
        f=stack.enter_context(source.open('rb'))
        g=stack.enter_context(path.open('rb') if verify else tmp.open('wb'))
        for seen,line in enumerate(f,1):
            original.update(line)
            item=next(records,None)
            if item is None:
                raise ValueError('Missing parent decision')
            i,key,offset,excluded,reason,blob=item
            row=json.loads(line)
            if (seen!=i or row['candidate_id']!=key.hex() or offset!=pos or excluded not in (0,1)):
                raise ValueError(f'Invalid binding at {stage} parent row {seen}')
            pos+=len(line)
            evidence=unpack(blob)
            if (evidence['excluded'] is not bool(excluded) or
                    evidence.get('stage',evidence['reason'])!=reason):
                raise ValueError(f'Verdict mismatch at {stage} parent row {seen}')
            proofs.update(key+bytes([excluded])+len(blob).to_bytes(8,'big')+blob)
            counts[('reject/' if excluded else 'keep/')+reason]+=1
            if excluded:
                continue
            survived+=1
            row[f'{n}{stage}']=f'{n}{stage}{survived}'
            data=(encode(row)+'\n').encode('ascii')
            if verify:
                if g.readline()!=data:
                    raise ValueError(f'Changed output at {stage} survivor {survived}')
            else:
                g.write(data)
            output.update(data)
        if seen!=total or kept!=survived or next(records,None) is not None or original.hexdigest()!=parent_sha:
            raise ValueError('Parent digest, decision count or retention mismatch')
        if verify:
            if g.read(1) or output.hexdigest()!=sha_out or proofs.hexdigest()!=sha_proofs:
                raise ValueError(f'Stage {stage} digest mismatch')
        else:
            g.flush()
            os.fsync(g.fileno())
    if not verify:
        tmp.replace(path)
        with db:
            db.execute('UPDATE stages SET sha=?,proof_sha=? WHERE stage=?',
                       (output.hexdigest(),proofs.hexdigest(),stage))
    return kept,output.hexdigest(),dict(counts)


def report(db,stage,reasons):
    return dict(stage=stage,**status(db)['stages'][stage],reasons=reasons)


def run_stage(db,source,out,n,stage,total,parent_sha,workers,options,cluster=None):
    path=catalogue(out,n,stage)
    with db:
        db.execute('INSERT OR IGNORE INTO stages(stage,total) VALUES(?,?)',(stage,total))
    row=db.execute('SELECT total,done,kept,elapsed,sha FROM stages WHERE stage=?',(stage,)).fetchone()
    if row[0]!=total:
        raise ValueError('Stage population changed')
    if row[4]:
        if sha(path)!=row[4]:
            raise ValueError('Published stage file changed')
        # The SQLite commit precedes the atomic report rename. A process can
        # stop between the two without losing any geometric decisions.
        report_path=out/f'{n}{stage}.json'
        if not report_path.exists():
            _,_,reasons=publish(db,source,path,n,stage,parent_sha,verify=True)
            save(report_path,report(db,stage,reasons))
        return row[2],row[4]
    if total and row[1]<total:
        print(f'{n}{stage}  starting at {row[1]:,}/{total:,}')
        if cluster is None:
            prewarm(stage)
        scan(db,stage,n,source,options,min(workers,(total+CHUNK[stage]-1)//CHUNK[stage]),row[:4],cluster)
    kept,checksum,reasons=publish(db,source,path,n,stage,parent_sha)
    save(out/f'{n}{stage}.json',report(db,stage,reasons))
    print(f'{n}{stage}  {total:,} parents  {kept:,} retained  {total-kept:,} excluded')
    return kept,checksum


def replays(db,stage,source,n,workers,which):
    """Fetch by stored byte offset. A replay must reproduce a genuine exclusion."""
    sql='SELECT id,pos,proof FROM decisions WHERE stage=? AND excluded=1'
    params=(stage,)
    if which!='all':
        sql+=' AND id=?'
        params+=(bytes.fromhex(which),)
    rows=db.execute(sql+' ORDER BY ordinal',params)
    count=0
    with source.open('rb') as stream:
        def tasks():
            while batch:=rows.fetchmany(24 if stage=='F' else 1):
                records=[]
                for key,pos,proof in batch:
                    stream.seek(pos)
                    records.append((stream.readline(),key,proof))
                yield stage,n,records
        for length in jobs(replay_batch,tasks(),1 if which!='all' else workers):
            count+=length
    return count
