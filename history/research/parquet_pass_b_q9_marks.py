"""Read all B marks directly on the final unmarked Q9 types in the frozen census.

Replays the immutable Air and cloud SQLite inputs. For a joined checkpoint,
supply that file alone. The files are never changed. The output only retains
aggregates, including a disjoint overlap table and a histogram of B-face counts.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from hashlib import sha256
import gzip
import json
from pathlib import Path
import sqlite3

from parquet_sixty_trivalent_sweep import DATA, atomic_json, encode_code, fingerprint

SRC=DATA/'parquet-sixty-single-quad'
OUT=DATA/'parquet-pass-b-union'/'q9-marks.json'


def mirror(r):
    return tuple(s[::-1] for s in (r[:1]+r[:0:-1]))


@cache
def menus():
    rings=json.loads((SRC/'summary.json').read_bytes())['patterns']['acute']['belts']
    table={}
    for row in rings:
        r=tuple(map(tuple,row['corner_states']))
        for k in (r,mirror(r)):
            assert table.setdefault(k,row['belt'])==row['belt']
    patterns=sorted(json.loads((DATA/'parquet-pass-b-degree-index.json').read_bytes())['patterns'])
    return table,{r:i for i,r in enumerate(patterns)}


def read_marks(code):
    table,patterns=menus(); qmask=pmask=number=0
    for i,(label,j,_) in enumerate(code):
        if label!=3:continue
        face=[i]
        while len(face)<5 and j!=i and code[j][0]==6:
            face.append(j);j=code[j][1]
        if len(face)!=5 or j!=i:continue
        ext=[]
        for d in face:
            s=[];k=code[code[d][2]][1]
            while k!=d:
                s.append(code[k][0]);k=code[code[k][2]][1]
                assert len(s)<=4
            ext.append(tuple(s[::-1]))
        deg=''.join(str(1+len(s)) for s in ext)
        name=min(deg,deg[0]+deg[:0:-1])
        pmask|=1<<patterns[name];number+=1
        if name=='43333':qmask|=1<<(table[tuple(ext)]-1)
    return qmask,pmask,number


def db(path):
    return sqlite3.connect(path.resolve().as_uri()+'?immutable=1',uri=True)


def read_chunk(work):
    path,lo,hi=work
    result=[]
    with db(path) as c:
        for key,compressed in c.execute("SELECT key,input FROM tasks NOT INDEXED WHERE rowid BETWEEN ? AND ? AND kind='metric' AND input IS NOT NULL",(lo,hi)):
            code=json.loads(gzip.decompress(compressed))
            assert key=='m:'+fingerprint(encode_code(code))
            result.append((bytes.fromhex(key[2:]), read_marks(code)))
    return result


def get(path):
    with (gzip.open(path,'rb') if path.suffix=='.gz' else path.open('rb')) as f:
        return json.load(f)


def digest(ids):
    h=sha256()
    for uid in sorted(ids):h.update(uid.hex().encode()+b'\n')
    return h.hexdigest()


def run(paths,prior,jobs):
    final=get(SRC/'b9-final/octagonal-caps/final-verdict.json')
    base=get(SRC/'b9-layer7-and-octagon.json')
    valid=set(bytes.fromhex(h) for h in get(SRC/'b9-final/summary.json.gz')['realized_codes'])
    old=set(base['layer_7']['codes'])|set(base['shared_octagonal_rim']['codes'])
    valid.update(bytes.fromhex(h) for h in old|set(final['new_to_q9_ids']))
    assert len(valid)==final['final_unmarked_pp'] and digest(valid)==final['final_unmarked_ids_sha256']
    print('Verified',len(valid),'unmarked positive type IDs',flush=True)
    data={}
    controls=0
    def add(key,marks):
        if key in valid:assert data.setdefault(key,marks)==marks
    def supplement(h,r):
        nonlocal controls
        if bytes.fromhex(h) not in valid:return
        code=encode_code(r['unmarked_code']);assert fingerprint(code)==h
        m=read_marks(code)
        from parquet_sixty_43443_controls import physical_b_layers
        full=list(physical_b_layers(r['facets']))
        q,d=menus();qm=pm=0
        for a in full:
            pm|=1<<d[''.join(map(str,a.degrees))]
            if a.degrees==(4,3,3,3,3):qm|=1<<(q[a.belt]-1)
        assert m==(qm,pm,len(full))
        add(bytes.fromhex(h),m)
        controls+=1
    for k,r in get(prior).items():
        if k in old:supplement(k,r)
    needed=set(final['new_to_q9_ids'])
    for f in sorted((SRC/'b9-final/octagonal-caps/anchored/shards').glob('*.json.gz')):
        for k,r in get(f)['maps'].items():
            if k in needed:
                supplement(k,r);needed.remove(k)
    assert not needed
    tasks=[]
    for path in paths:
        with db(path) as c:high,=c.execute('SELECT max(rowid) FROM tasks').fetchone()
        tasks.extend((path,i,min(i+11999,high)) for i in range(1,high+1,12000))
    from multiprocessing import get_context
    with ProcessPoolExecutor(max_workers=jobs,mp_context=get_context('spawn')) as pool:
        for i,chunk in enumerate(pool.map(read_chunk,tasks)):
            for k,v in chunk:add(k,v)
            if (i+1)%100==0:print('Read',i+1,'of',len(tasks),'blocks',len(data),'unique positive maps',flush=True)
    assert data.keys()==valid
    _,patterns=menus()
    hist=Counter();degrees=Counter();mult=Counter();slices=Counter();qbelts=Counter()
    q27={k for k,(q,p,n) in data.items() if q & (1<<26)}
    qold=get(SRC/'q27-bulk/q9-q27.json')
    assert len(q27)==qold['q9_with_q27'] and digest(q27)==qold['q9_q27_digest']
    other=((1<<27)-1)^((1<<8)|(1<<24)|(1<<26))
    for q,p,n in data.values():
        assert q & (1<<8) and p & (1<<patterns['43333'])
        flags=[name for name,on in [('T',p&(1<<patterns['33333'])),('Q25',q&(1<<24)),('Q27',q&(1<<26)),('otherQ',q&other)] if on]
        hist['+'.join(flags) or 'Q9 alone in these four tests']+=1
        mult[n]+=1
        degrees[p]+=1;qbelts[q]+=1
        slices[q,p]+=1
    return dict(complete=True,verified_positive_q9_maps=len(data),union_ids_sha256=digest(valid),q27_intersection_sha256=digest(q27),
                checked_against_facet_reader=controls,single_belt_numbers='Bit 0 denotes Q1.',degree_words=sorted(patterns),
                intersections_within_q9=dict(sorted(hist.items())),number_of_B_faces=dict(sorted(mult.items())),
                degree_mask_counts=dict(sorted(degrees.items())),single_belt_mask_counts=dict(sorted(qbelts.items())),
                paired_masks=[(q,p,n) for (q,p),n in sorted(slices.items())])


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('databases',nargs='+',type=Path)
    cli.add_argument('--jobs',type=int,default=4)
    cli.add_argument('--prior',type=Path,default=Path.home()/'parquet-b9-sweep/output/parquet-sixty-single-quad/b9-batch-prior.json.gz')
    a=cli.parse_args()
    if not __debug__ or a.jobs<1:cli.error('Enable assertions and give a positive worker count')
    report=run(a.databases,a.prior,a.jobs)
    atomic_json(OUT,report)
    print(report['intersections_within_q9'],flush=True)
