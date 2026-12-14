"""Pass Z via pass B's canonical contractions. This is a catalogue experiment.

extract uses the proved Z catalogue to obtain the list of bases.
develop reads just those bare bases and computes their full descendants.
check compares unrooted labelled codes after development.
"""
import argparse
from collections import Counter
import csv
import json
from multiprocessing import get_context
import os
from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'research/b_universal'))
for key in ('OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[key]='1'
from census import CoreTopology, load_maps, dump_maps, restore, unsaturate, bevels, phase, summary
from wheels import contract
from from_z import base
from parquet_rim10_search_topology import map_code
from fold_test import valid
from length_test import matrix, feasible, GROWTH
from openings import vertex_actions, allowed
from certify_small import fans_of, StarCache, links
from flint import fmpz_mat

Z = ROOT/'output/z-universal/strict/terminal-growth/sources/generation/types.jsonl'
OUT = ROOT/'output/z-universal/angular'


whole_alphabet = False


def catalogue():
    with Z.open() as f:
        for line in f:
            yield map_code([(tuple(v),tuple(w)) for v,w in json.loads(line)['faces']],None)


def collapse(c):
    core,_ = contract(c)
    return core,base(core)


def has_z(t):
    return any(len(f)==4 and any(t.label[d]==t.label[t.follow[d]]==3 for d in f)
               for f in t.faces)


def extract(out,pool):
    data=set(catalogue())
    pairs=pool.map(collapse,sorted(data),chunksize=12)
    cores={c for c,b in pairs}
    bases={b for c,b in pairs}
    dump_maps(out/'bases.json.gz',bases)
    summary(out/'extraction.json',dict(from_classified_types=len(data),cores=len(cores),
             bases=len(bases),without_Z=sum(not has_z(CoreTopology(b)) for b in bases),
             largest_core=max(Counter(c for c,b in pairs).values()),
             largest_base=max(Counter(b for c,b in pairs).values())))


def five(t):
    return all(len(f)<=4 or (len(f)==5 and t.label[f[0]]==5) for f in t.faces)


def invert(b):
    # A 3535 opening can only lengthen the words of the two banks.
    assert base(b)==b and five(CoreTopology(b))
    return {c for m in bevels.variants(b) for c in restore(m)[1] if five(CoreTopology(c))}


def triangles(t):
    return {s[0]:tuple(d for d in s if t.label[d]==3) for s in t.stars
            if s[0] in t.optional and all(len(t.faces[t.fid[d]])==3 for d in s if t.label[d]==3)}


def preliminary(c):
    t=CoreTopology(c)
    pairs=triangles(t)
    if not whole_alphabet and not pairs and not has_z(t):return 'no Z'
    if not valid(t):return 'fold'
    cols,slots=matrix(t)
    old=set(range(len(cols)-len(slots)))
    no={slots[i] for i in slots if i not in pairs}
    if not feasible(cols,old,no):return 'no lengths'
    if not whole_alphabet and not has_z(t) and not any(feasible(cols,old|{slots[i]},no) for i in pairs):
        return 'no cut'
    return 'possible'


def link_certificate(t):
    fans,n=fans_of(t)
    proposal=cache.predict(fans,n)
    if proposal is None and whole_alphabet and 6 not in t.label:
        from angular_model import model
        try:
            proposal=model(t)
        except (ValueError,AssertionError,ArithmeticError,StopIteration):
            pass
    if proposal is None:
        text=f'1 {len(fans)} {n}\n'+''.join(w+' '+' '.join(map(str,q))+'\n' for w,q in fans)
        row=subprocess.check_output([binary],input=text,text=True).split()
        assert row[0]=='1'
        if row[1]=='1':
            assert len(row)==4
            return None
        assert row[1]=='0' and len(row)==4+n
        proposal=cache.solve(fans,list(map(float,row[4:])))
    cert,flat=proposal
    if flat:
        assert links.verify(fans,n,cert)
        return None
    # allowed() verifies the full strict link system before using its folds.
    return cert


def balance(cols,slots):
    """Strict balance of all permanent columns and exactly the selected cuts."""
    perm=[col for group in cols[:len(cols)-len(slots)] for col in group]
    def good(C):
        if not C:return True
        ok,cert=phase.lengths._phase_one(C)
        assert phase.lengths._verified(C,ok,cert)
        return ok
    # A positively balanced block permits arbitrary signed increments in
    # its span. Project that span away, just as in pass B.
    block=perm
    rest=[]
    while block and slots:
        ok,y=phase.lengths._phase_one(block)
        assert phase.lengths._verified(block,ok,y)
        if ok:break
        keep=[]
        for c in block:
            (rest if sum(a*b for a,b in zip(c,y)) else keep).append(c)
        assert len(keep)<len(block)
        block=keep
    if block and slots:
        M=fmpz_mat(block)
        K,n=M.nullspace()
        assert M.rank()+n==M.ncols() and K.rank()==n and (M*K).is_zero()
        def project(group):
            if not group:return []
            return [[int(row[j]) for j in range(n)] for row in (fmpz_mat(group)*K).tolist()]
        cols={i:project(cols[i]) for i in slots.values()}
        perm=project(rest)
    return lambda S:good(perm+[col for v in S for col in cols[slots[v]]])


def expand(c):
    t=CoreTopology(c)
    cert=link_certificate(t)
    if cert is None:return None
    eligible=allowed(t,cert)
    pairs={v:p for v,p in triangles(t).items() if v in eligible}
    faces={v:{t.fid[d] for d in p} for v,p in pairs.items()}
    can_empty=whole_alphabet or has_z(t)
    group=list(vertex_actions(t))
    accept=balance(*matrix(t))
    def visit(free,selected):
        if selected or can_empty:
            if all(selected<=tuple(sorted(g[v] for v in selected)) for g in group) and accept(selected):
                q=unsaturate(c,[pairs[v] for v in selected])
                assert contract(q)==(c,len(selected)) and (whole_alphabet or has_z(CoreTopology(q)))
                yield q
        for j,v in enumerate(free):
            rest=[w for w in free[j+1:] if not faces[v]&faces[w]]
            yield from visit(rest,selected+(v,))
    data=list(visit(sorted(pairs),()))
    assert len(data)==len(set(data))
    return data


def develop(out,pool):
    bases=sorted(load_maps(out/'bases.json.gz'))
    candidates=set().union(*pool.map(invert,bases,chunksize=1))
    tests=Counter()
    survivors=[]
    for c,status in zip(sorted(candidates),pool.imap(preliminary,sorted(candidates),chunksize=9),strict=True):
        tests[status]+=1
        if status=='possible':survivors.append(c)
    children={}
    parents={}
    excluded=empty=0
    for c,qs in zip(survivors,pool.imap(expand,survivors,chunksize=3),strict=True):
        if qs is None:excluded+=1
        elif not qs:empty+=1
        else:
            assert children.keys().isdisjoint(qs)
            parents[c]=base(c)
            children.update(dict.fromkeys(qs,c))
    assert set(parents.values())==set(bases)
    dump_maps(out/'cores.json.gz',parents)
    dump_maps(out/'types.json.gz',children)
    bc={b:i for i,b in enumerate(bases)}
    cc={c:i for i,c in enumerate(sorted(parents))}
    with (out/'ancestry.tsv').open('w') as f:
        rows=csv.writer(f,delimiter='\t',lineterminator='\n')
        rows.writerow(['type','core','base'])
        for i,q in enumerate(sorted(children)):
            c=children[q]
            rows.writerow([i,cc[c],bc[parents[c]]])
    summary(out/'development.json',dict(input_bases=len(bases),trials=len(candidates),
        preliminary=tests,link_exclusions=excluded,no_feasible_matching=empty,
        cores=len(parents),types=len(children)))


def check(out,pool):
    data=set(catalogue())
    assert load_maps(out/'types.json.gz')==data
    pairs=pool.map(collapse,sorted(data),chunksize=12)
    cs={c for c,b in pairs}
    bs={b for c,b in pairs}
    assert cs==load_maps(out/'cores.json.gz') and bs==load_maps(out/'bases.json.gz')
    assert {c for c in cs if not five(CoreTopology(c))}==set()
    assert {b for b in bs if not five(CoreTopology(b))}==set()
    def metric(c):
        cols,slots=matrix(CoreTopology(c))
        return feasible(cols,set(range(len(cols)-len(slots))),set(slots.values()))
    bdir=ROOT/'output/b-universal/stages'
    common=bs & load_maps(bdir/'bases.json.gz')
    summary(out/'comparison.json',dict(equal_full_codes=True,types=len(data),cores=len(cs),
        bases=len(bs),nonmetric_bases=sum(not metric(b) for b in bs),
        bases_shared_with_B=len(common),cores_shared_with_B=len(cs&load_maps(bdir/'cores.json.gz')),
        types_on_common_bases=sum(b in common for c,b in pairs)))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('extract','develop','check'))
    p.add_argument('--out',type=Path,default=OUT)
    p.add_argument('--workers',type=int,default=6)
    args=p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    phase.install()
    with TemporaryDirectory() as folder:
        if args.action=='develop':
            cache=StarCache()
            binary=Path(folder)/'links'
            subprocess.run([*shlex.split(os.getenv('CXX','c++')),'-std=c++20','-O3',
                '-DZ_LINK_DEPTH=200',GROWTH/'link_boxes.cpp','-o',binary],check=True)
        with get_context('fork').Pool(args.workers) as pool:
            dict(extract=extract,develop=develop,check=check)[args.action](args.out,pool)
