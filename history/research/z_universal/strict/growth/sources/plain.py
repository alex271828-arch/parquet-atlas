"""One growth rule, with no rank test or prior source assumptions.

Partition the root collars by the presence of right angles. In maps with
none, the trapezoid is mandatory. The same vertex worker, length test,
disk budgets and dyadic link contractor are used in the two cases.
"""
import argparse,json,sys,shutil
from pathlib import Path
from early import G,Q,parallel,edit,profile_rim,balance_search,rim_search,insert


def menu(t,without):
    from run import charge
    words,roots,stats=json.loads((t/'menu.json').read_text())
    lines=(t/'table').read_text().splitlines()
    nw,nt=map(int,lines[0].split())
    assert len(words)==nw and lines[1]=='-1 128'
    if not without:return
    from collections import defaultdict
    by=defaultdict(list)
    for line in lines[3+nw:3+nw+nt]:
        r=list(map(int,line.split()))
        fs=tuple(words[j] for j in r[3:-2:2])
        if any('4' in w for w in fs):continue
        by[r[0]].append((r,fs))
    def priority(pair):
        r,fs=pair[1][0]
        return (1-r[1], -sum(map(charge,fs)), sum(map(len,fs)),fs)
    z=[]; records=[]
    for j,(_,options) in enumerate(sorted(by.items(),key=priority)):
        if options[0][0][1]:z.append(options[0][1])
        for r,fs in options:
            r[0]=j
            r[-1]=r[1]
            records.append(' '.join(map(str,r)))
    data=lines[:3+nw]+records+lines[3+nw+nt:]
    data[0]=f'{nw} {len(records)}'
    (t/'table').write_text('\n'.join(data)+'\n')
    stats.update(roots=len(z),retained=len(by))
    (t/'menu.json').write_text(json.dumps([words,z,stats]))


def build(t,without=False,hi=12,pre=None):
    if not 0<=hi<=12:raise ValueError('scope')
    t.mkdir(parents=True,exist_ok=True)
    if pre:
        for name in ['table','menu.json']:shutil.copy(pre/name,t/name)
        parallel.compile_worker(t)
        parallel.prepare(t)
    else:parallel.bundle(t)
    menu(t,without)
    rim_search.strengthen(t)
    balance_search.add_balance(t)
    insert(t)
    changes=[('hi = lo;',f'hi = {hi};'),('lo < 3 || lo > 12','lo < 0 || lo > hi'),
        ('Jobs(1) << (d-3)','Jobs(1) << d'),('ledger.insert(d-3,','ledger.insert(d,')]
    if without:
        changes.append(('(sector[root[i][0]] == 90)','(root[i].size()==4 && sector[root[i][0]]!=sector[root[i][2]])'))
    edit(t/'parallel.cpp',changes)
    profile_rim.build(t)
    print('roots',len(json.loads((t/'menu.json').read_text())[1]))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('--table',type=Path)
    p.add_argument('--without-r',action='store_true')
    p.add_argument('--hi',type=int,default=12)
    a=p.parse_args()
    build(a.folder,a.without_r,a.hi,a.table)
