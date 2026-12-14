"""Extend anchored five-link pentagons without discretizing free seed folds.

On each boundary edge both the existing outer-link menu and the marked
pentagon's full spherical-link word can determine its missing dihedral.
A complete word permitting one or two missing sectors gives a finite
menu even where the unmarked residual curvature budget permits three.
"""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import cache
from itertools import product
import argparse
from flint import ctx
from parquet_c5_anchored import SEED,ROOT,WORDS,OUT,save,load,covered,certify_realization,code
from parquet_c5_anchored_five import prep,REAL,BELTS
from parquet_rim8_frames import edge_directions
from parquet_rim10_search_topology import Invalid,encode
from parquet_sixty_43343_interval import IntervalSurface
from parquet_sixty_single_quad_lazy import endpoint,angular_menu,candidate,strict_convex,_enlarged_link
from parquet_layer_links import dot,known_rays,convex,extra_rays
from parquet_mixed_chains import trig
from parquet_octagon_rim import link_fold

def seed(word=SEED):
    zero,one=REAL(0),REAL(1)
    f=((zero,zero,-one),(one,zero,zero))
    return encode([(tuple(range(len(word))),word,f[0],edge_directions(f,word))])

def gaps(target,labels):
    a=len(target);b=len(labels)
    if a<b:return ()
    return tuple({(target[i:]+target[:i])[b:] for i in range(a)
                  if (target[i:]+target[:i])[:b]==labels})

def valid(s,r):
    fs=s.facets;base=fs[0].ring
    outer={v for e in s.starts for v in e}
    for i,f in enumerate(r):
        v=base[i];want=(fs[0].word[i],*f[::-1])
        sectors=[face.word[face.ring.index(v)] for face in fs if v in face.ring]
        if Counter(sectors)-Counter(want):return False
        if v not in outer:
            if len(sectors)!=len(want):return False
            at=base[(i+1)%len(base)];angles=[fs[0].word[i]]
            while at!=base[i-1]:
                h=s.halfedges[at,v][0];p=fs[h];j=p.ring.index(v)
                angles.append(p.word[j]);at=p.ring[(j+1)%len(p.ring)]
            if tuple(angles)!=want:return False
    return True

@cache
def prescribed(fan,word,start):
    if not word:return endpoint(fan,start)
    choices=gaps(word,fan.labels)
    if not choices:return frozenset()
    if any(len(g)>2 for g in choices) or len(fan.labels)<2:return endpoint(fan,start)
    rays=known_rays(fan.labels,fan.folds)
    g=dot(rays[0],rays[-1]); k=len(fan.labels);out=set()
    for tail in choices:
        if len(tail)==0:
            if g!=1 or not strict_convex(rays[:-1]):continue
            ring=rays[:-1];w=fan.labels
            out.add((w[0] if start else w[-1],link_fold(ring,w,0)))
            continue
        if g==1 or g==-1 or not strict_convex(rays):continue
        if len(tail)==1:
            if trig(tail[0],True)[0]!=g:continue
            ring=rays
        else:
            t=extra_rays(rays,g,*tail)
            if t is None or not strict_convex([*rays,t]):continue
            ring=[*rays,t]
        w=fan.labels+tail
        out.add((tail[0],link_fold(ring,w,k)) if start else (tail[-1],link_fold(ring,w,0)))
    return frozenset(out)

def pivot(s,r,e,reverse=False):
    base=s.facets[0].ring
    target={v:(label,*f[::-1]) for v,label,f in zip(base,s.facets[0].word,r,strict=True)}
    fixed={(base[i],base[(i+1)%len(base)]):v for i,v in e.items()}
    best=None
    for a,b in (reversed(s.starts) if reverse else s.starts):
        sf=s.starts[a,b];ef=s.ends[a,b]
        if a not in target and b not in target:
            raw=angular_menu(sf,ef)
            if raw is None:continue
        else:
            sa=prescribed(sf,target.get(a,()),True);sb=prescribed(ef,target.get(b,()),False)
            hinge=fixed.get((a,b))
            if hinge is None and sa is None and sb is None:continue
            if hinge is not None:
                raw=[(hinge,w) for w in WORDS]
            elif sa is not None:
                raw=[(k,w) for label,k in sa for w in WORDS if w[1]==label]
            else:
                raw=[(k,w) for label,k in sb for w in WORDS if w[0]==label]
            raw=[(k,w) for k,w in raw if (sa is None or (w[1],k) in sa) and (sb is None or (w[0],k) in sb)
                and (a not in target or gaps(target[a],sf.labels+(w[1],)))
                and (b not in target or gaps(target[b],(w[0],)+ef.labels))]
            if (a,b) in fixed:
                i=base.index(a);raw=[(k,w) for k,w in raw if w[:2]==(r[(i+1)%len(base)][0],r[i][-1])]
        opts=tuple(t for k,w in raw if w in WORDS and (t:=candidate(s,(a,b),k,w)) is not None)
        if best is None or len(opts)<len(best[1]):
            best=((a,b),opts)
            if not opts:break
    return best

def solve(job):
    group,i,r,limit,reverse=job
    output=ROOT/f'grow-{group}-{i}.{int(reverse)}.json.gz'
    if output.exists():
        old=load(output)
        if old['limit']>=limit or not old['stats'].get('pending'):return old['stats']
    r=tuple(map(tuple,r))
    with ctx.workprec(192):
        e=prep(r)
        stack=[seed()]; stats=Counter();models={};free=[]
        while stack and stats['visited']<limit:
            fs=stack.pop();stats['visited']+=1
            try:s=IntervalSurface(fs)
            except Invalid:stats['invalid']+=1;continue
            if not valid(s,r):stats['other_star']+=1;continue
            if covered(s):stats['rerooted']+=1;continue
            if not s.starts:
                faces=[(f.ring,f.word) for f in fs];key=code(faces)
                if key not in models:
                    d=certify_realization(fs);assert d['status'] in ('realized','infeasible')
                    models[key]=dict(**d,faces=faces)
                stats['closed']+=1;continue
            p=pivot(s,r,e,reverse)
            if p is None:
                stats['free']+=1;free.append(tuple((f.ring,f.word) for f in fs));continue
            if not p[1]:stats['empty']+=1
            stack.extend(s.advance(p[0],c) for c in p[1])
        stats['pending']=len(stack)
    save(output,dict(group=group,id=i,limit=limit,stats=stats,models=models,free=free))
    return stats

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--workers',type=int,default=4);ap.add_argument('--limit',type=int,default=1000)
    ap.add_argument('--group',choices=('strict_fixed','strict_free','both'),default='both')
    ap.add_argument('--reverse',action='store_true')
    a=ap.parse_args();groups=load(BELTS)['groups']
    jobs=[(g,i,r,a.limit,a.reverse) for g,rs in groups.items() if a.group in ('both',g) for i,r in enumerate(rs,1)]
    with ProcessPoolExecutor(a.workers) as pool:
        t=Counter()
        for v in pool.map(solve,jobs):t.update(v)
    print(len(jobs),t,flush=True)
