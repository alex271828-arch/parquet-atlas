"""Sew whole-face collars under exact vertex and face counts, up to reflection.

Every occurrence of a vertex uses the cyclic corner roles in its prescribed
star exactly once. The sum of the role demands is a bound throughout sewing.
Each body has a face incident to a chosen mandatory role. Root at the least
such collar in the table and try all compatible partners of an exposed side.
"""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
from functools import lru_cache
from hashlib import sha256
import fcntl
import os
import platform
import shlex
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic
import subprocess

from collar_search import output_map, register_surface
from collar_inventory import role,face_type
from eight_tiles import write_table

HERE=Path(__file__).resolve().parent


@lru_cache(maxsize=8)
def build_gluer(cache_dir=None):
    """Compile once per source, host and compiler. Concurrent invocations share the binary."""
    directory=Path(cache_dir or HERE.parents[1]/'tmp/z-universal/bin').resolve()
    directory.mkdir(parents=True,exist_ok=True)
    source=HERE.parent/'z_core_pilot/eight_tri_glue.cpp'
    cc=shlex.split(os.environ.get('CXX','c++'))
    flags=['-std=c++17','-O3']
    version=subprocess.check_output(cc+['--version'])
    fingerprint=sha256(source.read_bytes()+version+repr((cc,flags,platform.machine(),os.name)).encode()).hexdigest()
    binary=directory/f'star-glue-{fingerprint}'
    with (directory/'.star-glue.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if not binary.exists():
            with TemporaryDirectory(dir=directory) as folder:
                draft=Path(folder)/'glue'
                subprocess.run([*cc,*flags,source,'-o',draft],check=True)
                draft.replace(binary)
    return binary


def sew(rows,stars,mults,inventory,binary,node_limit,deadline=None,grouped_obliques=False):
    quotas=Counter()
    for w,n in zip(stars,mults):
        if n:
            for i in range(len(w)):
                quotas[role(w[i:]+w[:i])]+=n
    eligible=defaultdict(list)
    for i,r in enumerate(rows):
        for key in set(map(role,r['fans'])):eligible[key].append(i)
    if not rows or any(not eligible[k] for k in quotas):
        return dict(exhausted=True,nodes=0,rooted=0,surfaces=[],roots=0)
    anchor=min(quotas,key=lambda k:(len(eligible[k]),quotas[k],k))
    roots=eligible[anchor]
    fixed=set(roots)
    rows=[rows[i] for i in roots]+[row for i,row in enumerate(rows) if i not in fixed]
    # write_table numbers the rooted oriented stars in this order.
    words=sorted({w[i:]+w[:i] for r in rows for s in r['fans']
                  for w in (s,s[0]+s[:0:-1]) for i in range(len(w))})
    counts=Counter(inventory)
    def kind(row):
        k=face_type(row['fans'])
        return 'Q' if grouped_obliques and k in ('A','Z') else k
    if grouped_obliques:
        counts['Q']=counts.pop('A',0)+counts.pop('Z',0)
    roles=sorted(quotas);kinds=sorted(counts)
    keys={a:i for i,a in enumerate(roles+kinds)}
    caps=[quotas[s] for s in roles]+[counts[k] for k in kinds]
    with TemporaryDirectory() as folder:
        d=Path(folder);write_table(rows,d/'table')
        slotfile=d/'slots'
        slotfile.write_text(' '.join(map(str,[len(caps),*caps,*(keys[role(w)] for w in words),
                                     *(keys[kind(r)] for r in rows)]))+'\n')
        out=d/'maps'
        args=[binary,d/'table',str(inventory.get('P',0)),str(inventory.get('T',0)),'0',str(node_limit),
              out,str(len(roots)-1),'-',str(sum(mults)),slotfile]
        timeout=None if deadline is None else max(0.,deadline-monotonic())
        try:
            proc=subprocess.run(args,capture_output=True,text=True,check=True,timeout=timeout)
        except subprocess.TimeoutExpired as exc:
            raise TimeoutError('gluing deadline') from exc
        stats=[line.split() for line in proc.stdout.splitlines()]
        if [int(line[0]) for line in stats]!=list(range(len(roots))):
            raise RuntimeError('missing root branch')
        maps={}
        with out.open() as f:
            for line in f:
                surface=[]
                for face in line.split():
                    darts=[tuple(map(int,tag.split('/'))) for tag in face.split(',')]
                    surface.append(([v for v,_ in darts],[int(words[j][0]) for _,j in darts]))
                if grouped_obliques and sum(len(w)==4 and w[0]!=w[2] for _,w in surface)<2:
                    continue
                register_surface(maps,output_map(surface))
    return dict(exhausted=all(int(row[3]) for row in stats),roots=len(roots),
                nodes=sum(int(r[1]) for r in stats),rooted=sum(int(r[2]) for r in stats),
                surfaces=list(maps.values()))


def case(args):
    idx,rows,stars,mults,inv,binary,limit,deadline,grouped=args
    return idx,sew(rows,stars,mults,inv,binary,limit,deadline,grouped)


def assemble(rows,masks,stars,profiles,inventory,workers,node_limit,*,binary=None,pool=None,
             offset=0,detailed=True,deadline=None,grouped_obliques=False):
    """Sew one batch and return canonical maps and exact coverage counters."""
    live=0
    for mask in masks:
        live|=mask
    reachable=[i for i in range(len(profiles)) if live & (1<<i)]
    totals=Counter()
    maps={}
    cases=[]
    exhausted=True
    started=monotonic()
    if reachable and binary is None:
        binary=build_gluer()
    def jobs():
        for i in reachable:
            local=[row for row,mask in zip(rows,masks) if mask & (1<<i)]
            yield i+offset,local,stars,profiles[i],inventory,binary,node_limit,deadline,grouped_obliques
    own=ProcessPoolExecutor(workers) if reachable and workers>1 and pool is None else nullcontext(pool)
    with own as executor:
        replies=executor.map(case,jobs(),chunksize=8) if executor else map(case,jobs())
        for i,result in replies:
            surfaces=result.pop('surfaces')
            for surface in surfaces:
                register_surface(maps,surface)
            exhausted &= result['exhausted']
            if detailed:
                cases.append(dict(profile=i,map_ids=sorted(s['id'] for s in surfaces),**result))
            for field in ('roots','nodes','rooted'):
                totals[field]+=result[field]
    return dict(exhausted=exhausted,eligible_profiles=len(reachable),**totals,
                cases=cases,surfaces=[maps[k] for k in sorted(maps)],
                seconds=round(monotonic()-started,3))
