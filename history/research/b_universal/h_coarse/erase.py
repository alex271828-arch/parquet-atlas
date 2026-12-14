"""Diagnostic experiment on the recorded B and H angular bases.

Enumerate shared edge masks, quotient by deleted edges, and look each
parent up by its complete canonical map code. Repeat after one wheel.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from census import CoreTopology, load_maps, OUT, wheels, fuse, bevels, dump_maps
from audit import positive,phase
from wheels import fingerprint
from parquet_rim10_search_topology import map_code
from collections import Counter, defaultdict
from functools import lru_cache
import gzip, json

DEST=OUT/"h-coarse"

@lru_cache(None)
def choices(word):
    """Enumerate masks of surviving edges. Zero, straight, or five-word."""
    # Measure exterior turns in sixtieths of one full revolution.
    n=len(word)
    possible={0:()}
    for mask in range(1<<n):
        j=[i for i in range(n) if mask>>i&1]
        if len(j)<2:continue
        turns=[sum(60//word[k%n] for k in range(j[s-1]+1,i+1+(i<j[s-1])*n))
                     for s,i in enumerate(j)]
        assert sum(turns)==60
        if turns==[30,30]:possible[mask]=()
        elif all(v in (10,12,15,20) for v in turns) and set(turns) in ({20},{12},{15},{10,20}) and len(j)<=5:
            if len(j)==5 and turns!=[12]*5:continue
            possible[mask]=tuple(60//v for v in turns)
    return possible

def supports(t):
    """Branch on one face after propagating all forced edge statuses."""
    inv=[]
    for f in t.faces:
        w=tuple(t.label[d] for d in f)
        e=[1<<min(d,t.twin[d]) for d in f]
        inv.append([(sum(bit for i,bit in enumerate(e) if mask>>i&1),new)
             for mask,new in choices(w).items()])
    bits=[sum(1<<min(d,t.twin[d]) for d in f) for f in t.faces]
    def visit(active,live,dead):
        while True:
            before=(live,dead)
            domains=[]
            for i,D in enumerate(active):
                together=bits[i]
                any_live=0
                kept=[]
                for k,w in D:
                    if k&dead or (k^bits[i])&live:continue
                    together&=k
                    any_live|=k
                    kept.append((k,w))
                if not kept:return
                live|=together
                dead|=bits[i]^any_live
                domains.append(kept)
            if (live,dead)==before:break
            active=domains
        todo=[i for i,D in enumerate(domains) if len(D)>1]
        if not todo:
            if sum(bool(D[0][1]) for D in domains)>=4:
                yield dead,[D[0][1] for D in domains]
            return
        i=min(todo,key=lambda i:len(domains[i]))
        for k,w in domains[i]:
            yield from visit(domains,live|k,dead|(bits[i]^k))
    yield from visit(inv,0,0)

def parent(t,dead,words):
    # Each erased spherical edge merges its two incident cells.
    root={v:v for v in t.vid}
    for d,m in enumerate(t.twin):
        if dead>>d&1:
            a,b=root[t.vid[d]],root[t.vid[m]]
            root={v:(a if w==b else w) for v,w in root.items()}
    faces=[]
    for f,w in zip(t.faces,words):
        if not w:continue
        v=tuple(root[t.vid[d]] for d in f if not (dead>>min(d,t.twin[d])&1))
        assert len(v)==len(w)==len(set(v))
        faces.append((v,w))
    assert len({v for r,w in faces for v in r})+len(faces)==sum(len(r) for r,w in faces)//2+2
    return map_code(faces,None)

def sig(b):
    t=CoreTopology(b)
    def letter(w):
        if w[0] in (4,5):return 'R' if w[0]==4 else 'P'
        return {3:'T',4:'A' if w[0]==w[2] else 'Z',5:'B',6:'H'}[len(w)]
    return ''.join(sorted(letter([t.label[d] for d in f]) for f in t.faces))

def z_source():
    src=OUT.parent/'z-universal/strict/terminal-growth/sources'
    return {map_code([(tuple(v),tuple(w)) for v,w in json.loads(line)['faces']],None) for p in
            [src/'boundary/no-z.jsonl',src/'generation/types.jsonl'] for line in p.open()}


def branch(b):
    s=sig(b)
    return ''.join(x for x in ('B','H') if x in s)

def wheel_witnesses(bases):
    """Which once-restored maps occur by retaining a single real wheel?"""
    witnesses={}
    for c in sorted(load_maps(OUT/'small/certified.json.gz')):
        x,tips=wheels.reduce(fuse(c),check=False)
        b=bevels.suppress(x)
        if b not in bases:continue
        for tip in tips:
            u=bevels.suppress(wheels.restore(x,[tip]))
            witnesses.setdefault((b,u),(fingerprint(c),tip))
    return witnesses

def enumerate_parents(u,tip,cert,z,lp):
    t=CoreTopology(u)
    hits={}
    trials=0
    for dead,words in supports(t):
        c=parent(t,dead,words)
        trials+=1
        if c not in hits or (dead.bit_count(),dead)<(hits[c].bit_count(),hits[c]):
            hits[c]=dead
    for c in hits:
        if c not in lp:lp[c]=positive(c)
        if c in z:assert lp[c]
    return dict(tip=tip,source=fingerprint(u),certificate=cert,trials=trials,
         parents=[dict(code=fingerprint(c),keep_P=sig(c).count('P')==sig(u).count('P'),
                  lengths=lp[c],in_Z=c in z,erase=[d for d in range(len(u)) if dead>>d&1])
                  for c,dead in sorted(hits.items())])

def report(rows):
    def count(xs):
        tags=Counter()
        sets=defaultdict(set)
        for row in xs:
            direct=row['direct']['parents']
            opened=[p for w in row['one_wheel'] for p in w['parents']]
            witnessed=[p for w in row['one_wheel'] if w['certificate'] for p in w['parents']]
            for mode,options in [('direct',direct),('wheel',opened),('witnessed_wheel',witnessed),
                                  ('either',direct+opened),('either_witnessed',direct+witnessed)]:
                for k,test in [('all',lambda p:True),('lengths',lambda p:p['lengths']),
                            ('in_Z',lambda p:p['in_Z']),('in_Z_keep_P',lambda p:p['in_Z'] and p['keep_P'])]:
                    ids={p['code'] for p in options if test(p)}
                    tags[mode,k]+=bool(ids)
                    sets[mode,k].update(ids)
        return dict(bases=len(xs),counts={m:{k:[tags[m,k],len(sets[m,k])] for j,k in tags if j==m} for m,_ in tags})
    out={name:count([r for r in rows if r['branch']==name]) for name in ['H','B','BH']}
    out['total']=count(rows)
    return out

def run():
    if not __debug__:raise RuntimeError("enable assertions")
    phase.install()
    bases=sorted(b for b in load_maps(OUT/'bases.json.gz') if max(x[0] for x in b)<=6 and branch(b))
    z=z_source()
    print('source',len(bases),len(z),flush=True)
    cert=wheel_witnesses(set(bases))
    print('witnessed pairs',len(cert),flush=True)
    rows=[]
    lp={}
    pairs=set()
    for b in bases:
        direct=enumerate_parents(b,None,None,z,lp)
        opened=[]
        for tip in wheels.tips(CoreTopology(b)):
            u=wheels.restore(b,[tip])
            assert wheels.reduce(u)[0]==b
            pairs.add((b,u))
            opened.append(enumerate_parents(u,tip,cert.get((b,u)),z,lp))
        rows.append(dict(base=fingerprint(b),word=sig(b),branch=branch(b),direct=direct,one_wheel=opened))
    assert set(cert)<=pairs
    result=report(rows)
    print(json.dumps(result),flush=True)
    bad=[(row['base'],w['tip'],p['code']) for row in rows for w in [row['direct']]+row['one_wheel']
         if w['tip'] is None or w['certificate'] for p in w['parents'] if p['lengths'] and not p['in_Z']]
    assert not bad, bad[:2]
    DEST.mkdir(parents=True,exist_ok=True)
    dump_maps(DEST/'parents.json.gz',lp)
    (DEST/'witnesses.json.gz').write_bytes(gzip.compress(json.dumps(rows,separators=(',',':')).encode(),mtime=0))
    (DEST/'summary.json').write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':run()
