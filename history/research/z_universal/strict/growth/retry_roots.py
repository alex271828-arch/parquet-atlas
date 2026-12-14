"""Retry interrupted roots only. Merge the log before collecting the maps."""
import argparse
import json
from pathlib import Path

def check(ok):
    if not ok:
        raise ValueError("mismatched sweep data")

def read(folder,d):
    name=f'd{d}'
    r=json.loads((folder/f'{name}.stats').read_text())
    log=[s.split() for s in (folder/f'{name}.log').read_text().splitlines()]
    check([int(x[0]) for x in log] == list(range(r['roots'])))
    check(all(int(x[5]) == 1 << (d-3) for x in log))
    check(sum(int(x[1]) for x in log)==r['nodes'])
    check(sum(int(x[2]) for x in log)==r['closed'])
    check(sum(x[3]=='0' for x in log)==r['open_roots'])
    return r, log

def worker(src,logs):
    code=(src/'parallel.cpp').read_text()
    tag='    if (s.live)\n        visit(s);'
    check(code.count(tag)==1)
    run=','.join('1' if r[3]=='0' else '0' for r in logs)
    return code.replace(tag, f'    static const bool retry[] = {{{run}}};\n    if (s.live && retry[family])\n        visit(s);')

def prepare(src,retry,d):
    r,log=read(src,d)
    check(r['open_roots']>0)
    retry.mkdir(parents=True,exist_ok=False)
    for name in ('table','worker.hpp','metric.hpp','vertex_domains.hpp','rank.hpp','rim.hpp'):
        if (src/name).exists():
            (retry/name).write_bytes((src/name).read_bytes())
    (retry/'parallel.cpp').write_text(worker(src,log))
    print('scheduled',r['open_roots'])

def merge(src,retry,d,dest):
    a,one=read(src,d)
    b,two=read(retry,d)
    check(worker(src,one)==(retry/'parallel.cpp').read_text())
    check((src/'table').read_bytes()==(retry/'table').read_bytes())
    check(a.get('terminal_only')==b.get('terminal_only') and len(one)==len(two))
    result=[]
    for f,s in zip(one,two):
        if f[3]=='1':
            check(s[1:4]==['0','0','1'])
        row=s.copy()
        for k in [1,2,*range(7,len(f))]:
            row[k]=str(int(f[k])+int(s[k]))
        row[4]=str(float(f[4])+float(s[4]))
        result.append(' '.join(row)+'\n')
    out=b.copy()
    for k in ('cpu_seconds','wall_seconds','load_seconds','splits','nodes','closed','patch_rejects','whole_rejects'):
        if k in a:
            out[k]=a[k]+b[k]
    out['started_roots']=max(a['started_roots'],b['started_roots'])
    out['passes']=[a,b]
    dest.mkdir(parents=True,exist_ok=False)
    name=f'd{d}'
    (dest/f'{name}.stats').write_text(json.dumps(out)+'\n')
    (dest/f'{name}.log').write_text(''.join(result))
    # Keep partial discoveries too. Collection canonicalizes every closed map.
    (dest/f'{name}.maps').write_bytes(b''.join((folder/f'{name}.maps').read_bytes() for folder in (src,retry)))
    (dest/'menu.json').write_bytes((src/'menu.json').read_bytes())
    read(dest,d)
    print('remaining',out['open_roots'])

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    p.add_argument('retry',type=Path)
    p.add_argument('--d',type=int,required=True)
    p.add_argument('--merge',type=Path)
    a=p.parse_args()
    if a.merge:
        merge(a.source,a.retry,a.d,a.merge)
    else:
        prepare(a.source,a.retry,a.d)

