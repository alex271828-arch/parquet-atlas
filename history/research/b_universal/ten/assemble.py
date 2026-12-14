"""Independent C10 base enumeration. No archive input. Run this file first,
then count.py to certify lower witnesses and all openings. Python 3.10, -B.
"""
from pathlib import Path
import sys,json
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
TMP=ROOT/'tmp/b-universal/ten'
OUT=ROOT/'output/b-universal/ten'
sys.path.insert(0,str(HERE.parent))
sys.path.insert(1,str(HERE.parents[1]))
from flint import ctx
from parquet_c10_belts import census, Q, M, D
import parquet_c10_layers as initial
from parquet_c10_anchored import frames
from parquet_sixty_33443_rim_screen import first_disk
from parquet_sixty_43343_interval import IntervalSurface
from parquet_sixty_single_quad_completion import IncompatiblePanels
from parquet_rim10_search_topology import Invalid, Surface, encode, map_code
from c20 import menu
from parquet_c16_direct_caps import pivot
from collections import Counter
T=(3,)*3
Z=(3,3,6,6)
B=(3,6,6,6,6)
H=(6,)*6
C=(10,)*10
W=menu(10)
initial.BUDGET=initial.get_catalogue((initial.RETIRED-{B})|{(k,)*k for k in (12,16,20)})
assert set(w for i in (3,4,5,6,8,10)for w in initial.BUDGET.corner_words(i))==set(W)
def starts(r):
  if not r['layers']:return
  ring=tuple(map(tuple,r['sectors']))
  ff=frames(ring)
  for j,(e,f) in enumerate(r['layers']):
    args=dict(edge_words=tuple(map(tuple,e)),corner_words=tuple(map(tuple,f)))
    try:
      fs=encode(first_disk(args,ff,C))
      IntervalSurface(fs)
    except (Invalid,IncompatiblePanels):
      continue
    yield j,fs

from census import CoreTopology,dump_maps,fuse,bevels,wheels
from collections import defaultdict
from time import monotonic
from parquet_c10_antiprism import start as anti
def bad(s):
    """An already complete occurrence of I, II or III."""
    horns=set()
    for f in s.facets:
        if f.word[0] not in (3,6):continue
        for i,a in enumerate(f.ring):
            if f.word[i-1]==f.word[i]==6:
                b=f.ring[i-1]
                if (a,b) in horns:return True
                horns.add((b,a))
    for f in s.facets:
        if f.word[0]==4:
            vals=[]
            for j,b in enumerate(f.ring):
                a=f.ring[j-1]
                if (b,a) not in s.halfedges:break
                g=s.facets[s.halfedges[b,a][0]]
                x,y=g.word[g.ring.index(b)],g.word[g.ring.index(a)]
                vals.append(x if x==y else -1)
            if (len(vals)==4 and vals[:2]==vals[2:] and 6 in vals and
                    any(k in vals for k in (5,8,10)) and all(len(s.rays[v])==3 for v in f.ring)):
                return True
        if f.word[0]==5 and all(3<=len(s.rays[v])<=4 for v in f.ring):
            if set(f.ring).intersection(v for v,w in s.starts):continue
            if all(sorted(g.word[g.ring.index(v)] for g in s.facets if v in g.ring) in ([5,6,6],[3,3,5,5]) for v in f.ring):
                from collections import defaultdict
                if all(len(s.rays[v])==3 or all(s.facets[s.halfedges[a,b][0]].word[s.facets[s.halfedges[a,b][0]].ring.index(v)]==3 for a,b in ((v,f.ring[j-1]),(f.ring[(j+1)%5],v))) for j,v in enumerate(f.ring)):
                    return True
    return False
def reducing(t):
    return bool(wheels.wheels(CoreTopology(t))) or bevels.suppress(t)!=t or fuse(t)!=t
def explore(root,maximum):
    stack=[root]
    seen=set()
    stats=Counter()
    free=[]
    while stack:
        fs=stack.pop()
        stats['seen']+=1
        try:s=IntervalSurface(fs)
        except Invalid:
            stats['invalid']+=1
            continue
        if blocked(s) or bad(s) or (0<maximum<5 and most(s,maximum)):
            stats['early']+=1
            continue
        if not s.starts:
            assert len(s.rays)-len(s.halfedges)//2+len(fs)==2
            c=map_code([(f.ring,f.word) for f in fs],None)
            if reducing(c):stats['red']+=1
            else:
                stats['closed']+=1
                seen.add(c)
            continue
        v=pivot(s,False,words=W)
        if v is None:
            stats['free']+=1
            free.append(fs)
            continue
        e,opts=v
        if not opts:stats['empty']+=1
        stack.extend(s.advance(e,o)for o in opts)
    return seen,free,stats
def blocked(s):
    # At a rectangle with opposite 66 flanks and a D on either side,
    # the same trivalent D is forced at the other two ends (the
    # 144-degree gap can only be filled by D, or by two 3's which
    # do not span it). It would be removed by operation III.
    for f in s.facets:
        if f.word[0]!=4:continue
        tab=[]
        for j,b in enumerate(f.ring):
            a=f.ring[j-1]
            if (b,a) not in s.halfedges:
                tab.append(None); continue
            g=s.facets[s.halfedges[b,a][0]]
            x,y=g.word[g.ring.index(b)],g.word[g.ring.index(a)]
            tab.append(x if x==y else -1)
        if any(tab[j]==10 and tab[j-1]==tab[(j+1)%4]==6 for j in range(4)):return True
    return False
def most(s,m):
    """There is a better D-D root in this partial map."""
    for f in s.facets[1:]:
        if f.word[0]!=10:continue
        pairs=sum((b,f.ring[j-1]) in s.halfedges and s.facets[s.halfedges[b,f.ring[j-1]][0]].word[0]==10 for j,b in enumerate(f.ring))
        if pairs>m:return True
    return False
from census import load_maps,phase
from parquet_rim10_known_maps import cupola
from census import restore,classify,peel

def faces(t):
 return [(tuple(t.vid[d]for d in f),tuple(t.label[d]for d in f))for f in t.faces]
def pair(t):
 return any(t.label[d]==t.label[e]==10 for d,e in enumerate(t.twin))
def star(t):
 return {d:tuple(t.label[r]for r in s[s.index(d)+1:]+s[:s.index(d)])for s in t.stars for d in s}
def cap(c):
 t=CoreTopology(c); fs=faces(t);st=star(t)
 for j,(v,w) in enumerate(fs):
    if w!=C:continue
    kind={tuple(sorted(st[d]))for d in t.faces[j]}
    if not (kind in [{(3,10)},{(3,3,3)},{(3,4)},{(4,4)},{(4,5)}] or kind<={(3,5),(3,6)}):continue
    for co in (v,v[1:]+v[:1]):
        child=map_code(fs[:j]+fs[j+1:]+cupola(co,True,len(c)),None)
        yield child
def featured(t):
 """Every possible B necessarily has marking T22 or Q25."""
 if t.optional or wheels.tips(t):return False
 st=star(t)
 if any(st[d] in ((3,3,3),(4,3,4)) and t.label[d]==3 for d in st):return False
 sites={t.vid[d]for d,e in enumerate(t.twin)if t.label[d]==t.label[e] in (5,8,10) and sorted(st[d])==[3,t.label[d]] and sorted(st[e])==[3,t.label[d]]}
 for f in t.faces:
    if t.label[f[0]] not in (3,6):continue
    for d in f:
        if t.label[d]!=3:continue
        if any(t.label[g]==3 and t.vid[g] not in sites for g in f if g!=d):continue
        if st[d] not in ((10,10),(4,5,4)):return False
        if any((t.label[g]==6 and sorted(st[g])!=[4,10]) or (t.label[g]==3 and st[g]!=(10,10)) for g in f if g!=d):return False
 return True
def examine(bases):
 phase.install()
 n=0;res=set();hist=Counter();kept=set()
 for c in bases:
    assert not reducing(c)
    for m in bevels.variants(c):
        N,cands=restore(m);n+=N
        for q in cands:
            if q in res:continue
            res.add(q);v=classify(q);hist[v]+=1
            if v=='kept':kept.add(q)
 print(n,len(res),hist,len(kept),flush=True)
 bs={bevels.suppress(peel(fuse(c)))for c in kept}
 print('bases',len(bs))
 dump_maps(OUT/'survivors.json.gz',kept)
 dump_maps(OUT/'bases.json.gz',bs)
 return dict(raw=n,distinct=len(res),filters=hist,kept=len(kept),bases=len(bs))

def seat_phases(row):
    """Necessary dihedral inequality at a seat of a Y^5 crown."""
    from parquet_c10_belts import window,advance
    from parquet_gj_angle_checks import fold_cosine
    from parquet_mixed_chains import REAL
    from parquet_c10_antiprism import symmetric_fold
    ring=tuple(map(tuple,row['sectors']))
    walls=[fold_cosine(10,3,4),fold_cosine(10,4,3)]
    if ring==(Q,)*10:
        angles=[symmetric_fold()]*10
    else:
        j=next(i for i,z in enumerate(ring) if len(z)==2)
        x=window(ring[j])[0]
        angles=[None]*10
        for k in range(10):
            i=(j+k)%10
            x=advance(ring[i],x)
            angles[i]=x
        assert x==window(ring[j])[0]
    return [p for p in range(2) if all(REAL.gt(v+walls[(i+p)%2],0) for i,v in enumerate(angles))]

def finish(direct, *, angular_only=False):
    # In a base with adjacent decagons choose a root with the
    # most adjacent decagons. It cannot be the open crown.
    paired={c for c in direct if pair(CoreTopology(c))}
    child={z for c in direct-paired for z in cap(c)}
    other={z for c in paired for z in cap(c)}
    assert all(pair(CoreTopology(c)) for c in other)
    raw=(direct|child)-paired
    assert all(not pair(CoreTopology(c)) and not bevels.sites(c) for c in raw)
    dump_maps(OUT/'paired.json.gz',paired)
    dump_maps(OUT/'angular.json.gz',direct)
    dump_maps(OUT/'raw.json.gz',raw)
    report=dict(direct=len(direct),paired=sum(pair(CoreTopology(c))for c in direct),
                crowns=len(child),paired_children=len(other),union=len(direct|child),unpaired=len(raw))
    if not angular_only:
        report.update(examine(raw))
    print(report,flush=True)
    (OUT/'summary.json').write_text(json.dumps(report,indent=2)+'\n')

def generate(*, angular_only=False):
    from parquet_sixty_single_quad_lazy import CATALOGUE
    from parquet_c10_dimer_cycle import WORDS
    assert all(w in CATALOGUE.corner_words(w[0]) for w in W)
    assert {w[:3] for w in W}=={w[:3] for w in WORDS}
    rows=census()['belts']
    direct=set()
    log=[]
    free_count=0
    for r in rows:
        i=r['id']
        if r['family']=='M,D':
            log.append(dict(id=i,kind='continuous dimer exclusion'))
            continue
        if r['family']=='333':
            assert i==1
            data=enumerate([anti(T),anti(Z)])
            n=2
        else:
            r['layers']=initial.layers(r)['layers']
            n=len(r['layers'])
            data=starts(r)
        maximum=sum(10 in x for x in r['sectors'])//2
        stats=Counter()
        closed=set()
        for j,f in data:
            stats['starts']+=1
            seen,free,u=explore(f,maximum)
            stats.update(u)
            closed.update(seen)
            for fs in free:
                free_count+=1
                assert i==91 and fs==f and len(fs)==11
                assert Counter(tuple(sorted(g.word)) for g in fs)==Counter({C:1,Z:5,(4,)*4:5})
        if n:
            phases=seat_phases(r)
            if phases:assert i in (1,41,82,89,90) or 73<=i<=80
        else:phases=[]
        direct.update(closed)
        record=dict(id=i,ring=r['sectors'],layers=n,stats=stats,closed=len(closed),seat=phases)
        print(i,n,stats['seen'],len(closed),phases,flush=True)
        log.append(record)
    assert free_count==1
    (OUT/'walk.json').write_text(json.dumps(log,indent=2)+'\n')
    finish(direct,angular_only=angular_only)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--angular-only',action='store_true',help='stop before inverse operations')
    parser.add_argument('--out',type=Path,default=OUT)
    args=parser.parse_args()
    OUT=args.out.resolve()
    OUT.mkdir(exist_ok=True,parents=True)
    with ctx.workprec(192):
        generate(angular_only=args.angular_only)
