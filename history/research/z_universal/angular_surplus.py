"""Replay every new map from the old long runs and the four extra probes.

With --collect, archive the probes and import only proposed weak-fan
certificates from the previous screens. Full canonical codes identify
duplicates. Every additional exclusion is checked anew. Without --collect,
replay using the frozen evidence and baseline search. For the baseline's
earlier exclusions run angular_sieve.py --verify on the search directory.

The last step takes the support survivors from both screens and uses
the ordinary regular-faced classification only on pure T,R,P codes.
It never reads a pass Z catalogue or a list of developed bases. This
checks the maps found, without claiming coverage of unfinished trees.
"""
import argparse
from collections import Counter
import csv
import gzip
import json
from multiprocessing import get_context
import os
from pathlib import Path
import shlex
import subprocess
from tempfile import TemporaryDirectory

from angular import GROWTH, dump_maps, load_maps, map_code, phase, summary
from angular_reconcile import OUTPUT, SEARCH, WORK, digest
from angular_sieve import finish, preliminary, test
from five import decode

SOURCES={'p5':'probe/p5.maps',**{k:f'{k}/closed.maps' for k in 'def'}}


def proposals(work,extra):
    weak={}
    sources={}
    for name in ('first','second','third'):
        folder=work/name
        codes=sorted(load_maps(folder/'raw.json.gz'))
        for c in set(codes) & extra:
            assert c not in sources
            sources[c]=name
        with gzip.open(folder/'weak.jsonl.gz','rt') as f:
            for line in f:
                i,sha,cert=json.loads(line)
                assert 0<=i<len(codes)
                c=codes[i]
                if c in extra:
                    assert finish.fingerprint(c)==sha and c not in weak
                    weak[c]=cert
    return sources,weak


def collect(args):
    out=args.out
    out.mkdir(parents=True,exist_ok=True)
    for key,file in SOURCES.items():
        raw=(args.work/file).read_bytes()
        log=(args.work/file).with_name('p5.log' if key=='p5' else 'run.log')
        assert len(raw.splitlines())==sum(int(line.split()[2]) for line in log.read_text().splitlines())
        (out/(key+'.maps.gz')).write_bytes(gzip.compress(raw,compresslevel=4,mtime=0))


def union(args,pool):
    base=load_maps(args.search/'raw.json.gz')
    groups={'prior':load_maps(args.out.parent/'raw.json.gz')}
    assert not groups['prior'] & base
    for key in SOURCES:
        with gzip.open(args.out/(key+'.maps.gz'),'rt') as f:
            codes=set(pool.imap_unordered(decode.decode,f,chunksize=40))
        groups[key]=codes-base
        print(key,len(codes),'unrooted,',len(groups[key]),'additional to baseline',flush=True)
    extra=set.union(*groups.values())
    print('distinct additional codes',len(extra),flush=True)
    return groups,extra


def verdict(task):
    state=finish.replay_base(task)
    if state!='screened':return state
    if test(task[0])=='excluded':return 'infeasible support'
    return 'survivor'


def replay(args,groups,extra,pool):
    out=args.out
    raw=out/'raw.json.gz'
    weak=out/'weak.jsonl.gz'
    if args.collect:
        # Include every historical candidate outside the four probe files
        # as a separate control. These do not change root coverage.
        union=set.union(*(load_maps(args.work/f/'raw.json.gz') for f in ('first','second','third')))
        groups['controls']=union-extra-load_maps(args.search/'raw.json.gz')
        assert extra<=union
        dump_maps(out/'controls.json.gz',groups['controls'])
    else:
        groups['controls']=load_maps(out/'controls.json.gz')
    assert extra.isdisjoint(groups['controls'])
    codes=sorted(extra|groups['controls'])
    if args.collect:
        sources,certs=proposals(args.work,set(codes))
        assert sources.keys()==set(codes)
        dump_maps(raw,codes)
        with gzip.open(weak,'wt') as f:
            for i,c in enumerate(codes):
                if c in certs:print(json.dumps([i,finish.fingerprint(c),certs[c]],separators=(',',':')),file=f)
    else:
        assert set(codes)==load_maps(raw)
        certs={}
        with gzip.open(weak,'rt') as f:
            for line in f:
                i,sha,cert=json.loads(line)
                assert 0<=i<len(codes)
                c=codes[i]
                assert c not in certs and finish.fingerprint(c)==sha
                certs[c]=cert
    print('rechecking',len(codes),'codes, including',len(certs),'weak fan certificates',flush=True)
    results={}
    tasks=((c,certs.get(c)) for c in codes)
    for c,label in zip(codes,pool.imap(verdict,tasks,chunksize=12),strict=True):
        results[c]=label
        if len(results)%2000==0:print(len(results),Counter(results.values()),flush=True)
    kept={c for c,s in results.items() if s=='survivor'}
    screened=kept|{c for c,s in results.items() if s=='infeasible support'}
    if args.collect:
        for folder in ('first','second','third'):
            maps={c for c in codes if sources[c]==folder}
            assert screened&maps==load_maps(args.work/folder/'screened.json.gz')&maps
            assert kept&maps==load_maps(args.work/folder/'bases.json.gz')&maps
    for fn,data in [('screened',screened),('bases',kept)]:
        if args.collect:dump_maps(out/(fn+'.json.gz'),data)
        else:assert load_maps(out/(fn+'.json.gz'))==data
    print('replay',Counter(results.values()),flush=True)
    return results


def main(args):
    if args.collect:collect(args)
    decode.words=json.loads((args.search/'menu.json').read_text())[0]
    phase.install()
    finish.preliminary=preliminary
    with TemporaryDirectory() as temp:
        finish.replay.BIN=Path(temp)/'links'
        subprocess.run([*shlex.split(os.environ.get('CXX','c++')),'-O3','-std=c++20',
                        '-DZ_LINK_DEPTH=200',GROWTH/'link_boxes.cpp','-o',finish.replay.BIN],check=True)
        with get_context('fork').Pool(args.workers) as pool:
            groups,extra=union(args,pool)
            results=replay(args,groups,extra,pool)
    report(args,groups,extra,results)


def ordinary_codes():
    # The ordinary Johnson–Zalgaller classification is the only external
    # classification here. Its list includes both chiral orientations,
    # and the cube and octahedron appear twice as known family members.
    from seed_small import ordinary
    names={}
    for name,faces in ordinary():
        c=map_code(faces,None)
        names.setdefault(c,[]).append(name)
    assert len(names)==75
    return names


def inventory(c):
    counts=Counter(k for k,_,_ in c)
    assert set(counts)<={3,4,5} and all(counts[k]%k==0 for k in counts)
    return tuple(counts[k]//k for k in (3,4,5))


def partition(codes,regular):
    # On pure T,R,P, a strict fan admits all unit lengths, since each face
    # closes. The unit realization is convex with the same maximal faces.
    # Comparing full codes already suffices. The stronger face-count test
    # is recorded below, and is not needed for other input data.
    pure={c for c in codes if all(k in (3,4,5) for k,_,_ in c)}
    return codes-pure,pure&regular.keys(),pure-regular.keys()


def report(args,groups,extra,results):
    out=args.out
    old=load_maps(args.search/'bases.json.gz')
    added={c for c,v in results.items() if v=='survivor'}
    assert old.isdisjoint(added)
    # Persist the same proof format accepted by angular_sieve.py --verify.
    checked=load_maps(out/'screened.json.gz')
    screen=Counter('screened' if c in checked else s for c,s in results.items())
    support={c:test(c) for c in checked}
    assert {c for c,s in support.items() if s!='excluded'}==added
    z={c for c,s in support.items() if s=='Z possible'}
    for filename,table in [('screen',dict(inputs=len(results),screening=screen,retained=finish.count(checked))),
                           ('support',dict(raw=len(results),screened=len(checked),support=Counter(support.values())))]:
        path=out/(filename+'.json')
        if args.collect:path.write_text(json.dumps(table,indent=2,sort_keys=True)+'\n')
        else:assert json.loads(path.read_text())==table
    names=ordinary_codes()
    mixed,pure,rejected=partition(old|added,names)
    stock={inventory(c) for c in names}
    with (out/'equilateral-crp.tsv').open('w') as f:
        table=csv.writer(f,delimiter='\t',lineterminator='\n')
        table.writerow(['T','R','P','names','code_sha256'])
        for c in sorted(names):table.writerow([*inventory(c),' / '.join(names[c]),finish.fingerprint(c)])
    with (out/'excluded-pure.tsv').open('w') as f:
        table=csv.writer(f,delimiter='\t',lineterminator='\n')
        table.writerow(['source','T','R','P','inventory_present','code_sha256'])
        for c in sorted(rejected):
            row=inventory(c)
            table.writerow(['baseline' if c in old else 'surplus',*row,int(row in stock),finish.fingerprint(c)])
    for c in added:
        if c in rejected:results[c]='excluded by regular-face theorem'
    with (out/'verdicts.tsv').open('w') as f:
        table=csv.writer(f,delimiter='\t',lineterminator='\n')
        table.writerow(['raw_index','code_sha256','sources','verdict'])
        for i,c in enumerate(sorted(results)):
            table.writerow([i,finish.fingerprint(c),','.join(k for k,s in groups.items() if c in s),results[c]])
    good=mixed|pure
    for fn,data in [('z-bases',z),('excluded-pure',rejected),('selected',good),('additional-survivors',good&added)]:
        if args.collect:dump_maps(out/(fn+'.json.gz'),data)
        else:assert load_maps(out/(fn+'.json.gz'))==data
    def counts(s):return Counter(results[c] for c in s)
    data=dict(sources={k:counts(v) for k,v in groups.items()},unique_extra=len(extra),extra_verdicts=counts(extra),
              including_controls=len(results),all_verdicts=counts(results),
              ordinary=dict(available=len(names),inventories=len(stock),support_pure=len(pure|rejected),
                   retained=len(pure),excluded_original=len(old&rejected),excluded_new=len(added&rejected),
                   absent_inventory=sum(inventory(c) not in stock for c in rejected)),
              mixed=len(mixed),selected=len(good),additional_selected=len(good&added),
              sha256={p.name:digest(p.read_bytes()) for p in sorted(out.glob('*.maps.gz'))})
    path=out/'replay.json'
    if not args.collect:assert json.loads(path.read_text())==data
    summary(path,data)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--collect',action='store_true')
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--work',type=Path,default=WORK)
    p.add_argument('--search',type=Path,default=SEARCH)
    p.add_argument('--out',type=Path,default=OUTPUT/'surplus')
    main(p.parse_args())
