"""Follow complete triangular stations to the far apex of each adjacent pentagon."""
from collections import namedtuple
from fractions import Fraction
from functools import cache
from itertools import product
from flint import ctx
from parquet_c6_quad_rims import Station,WORDS,LABELS,ADJACENT,gap_possible,read,OUT
from parquet_c6_mixed_rims import OutsideArchive
from parquet_hp_outer import spokes
from parquet_z_4444_continuous_cover import CLOSED,fan_menu
from parquet_z_3344_paired_anchors import save
from parquet_c10_dimer_cycle import verify_partition

T=(3,3,3)
Z=(3,3,6,6)
RING=128
Tip=namedtuple('Tip','left outerleft fl right outerright fr')
SIDE={k:{b for a,b in ADJACENT if a==k} for k in LABELS}
WILD=object()


def menu(w,hs):
    m=fan_menu(w,hs,LABELS,gap_possible)
    return WILD if m is CLOSED or m is None else m


def tips(m,basal_z):
    if m is WILD:return WILD
    result=[]
    for a,x,b,y,single in m:
        # A basal Z has quadrivalent acute seed corners and obtuse far
        # corners of degree at most four. A trivalent tip belongs to the
        # previously exhausted trapezoid catalogue.
        if basal_z and single:continue
        pairs=({(w[0],w[2]) for w in WORDS if w[1]==a} if single
               else product(SIDE[a],SIDE[b]))
        result.extend(Tip(a,p,x,b,q,y) for p,q in pairs)
    return result


def apex(st,ii,n,letters):
    z1,z2=(st.edges(Fraction(j,n)) for j in (ii,ii+1))
    z=[a.union(b) for a,b in zip(z1,z2)]
    h,p=spokes(6,st.r[0],z[-1],z[0])
    # h is next to the two triangles; p is next to the pentagonal panel.
    t=tips(menu((3,3,3),(h,h)),False)
    basal=tips(menu((3,6),(h,)),True)
    if t is WILD and 'T' in letters or basal is WILD and 'Z' in letters:return True
    tbl = {}
    if 'T' in letters:
        tbl['T']=[((v.outerleft,v.fl),(v.outerright,v.fr)) for v in t]
    if 'Z' in letters:
        # The second top end reverses the known 3,6 chain. Its left and
        # right entries are the mirror image of the first end's entries.
        tbl['Z']=[((l.outerleft,l.fl),(r.outerleft,r.fl)) for l,r in product(basal,repeat=2)
                  if l.right==r.outerright and r.right==l.outerright and l.fr.overlaps(r.fr)]
    def at_pentagon(s):
        a,x=s
        m=menu((5,3,a),(p,x))
        if m is WILD:return WILD
        return [(far,l) for a,l,_,_,_ in m for far in SIDE[a]]
    # For a station send each of its left and right rim folds to the
    # pentagon flanks. A complete local menu at a flank determines both the
    # label and fold that will arrive at the pentagon's far vertex.
    states={}
    for letter in set(letters):
        states[letter]=[]
        for l,r in tbl[letter]:
            ll,rr=at_pentagon(l),at_pentagon(r)
            if (ll is WILD or ll) and (rr is WILD or rr):states[letter].append((ll,rr))
        if not states[letter]:return False
    def join(u,v):
        if u is WILD or v is WILD:return True
        return any(menu((a,5,b),(d,e))!=() for a,d in u for b,e in v)
    s0,s1,s2=(states[letter] for letter in letters)
    # Each of the three upper pentagon vertices must simultaneously admit
    # the two propagated labels and a strictly convex completion.
    return any(join(r0,l1) and join(r1,l2) and join(r2,l0)
               for l0,r0 in s0 for l1,r1 in s1 for l2,r2 in s2)


def box(st,i,n):
    opts=st.choices(i,n,True)
    left=set()
    cache={}
    for e,b in opts:
        if any(w!=T for w in b):
            left.add('corner-Z')
            continue
        letters=''.join('T' if w==T else 'Z' for w in e[1::2])
        assert all(w==(5,)*5 for w in e[::2]) and all(w in (T,Z) for w in e[1::2])
        if letters not in cache:cache[letters]=apex(st,i,n,letters)
        if cache[letters]:left.add(letters)
    return tuple(sorted(left))


def segment(job):
    i,n,maxn=job
    with ctx.workprec(160):
        st=OutsideArchive(read('parquet-c6-quad-angular.json.gz')['rings'][127])
        for j, rows in enumerate(st.rows):
            st.rows[j]=[r for r in rows if r[0]==r[2]==T]
        todo=[(i,n)];excluded=[];kept=[]
        while todo:
            j,d=todo.pop()
            choices=box(st,j,d)
            if not choices:excluded.append((j,d))
            elif maxn==d:kept.append((j,choices))
            else:todo.extend(((2*j,2*d),(2*j+1,2*d)))
        return excluded,kept


def run(maxn,workers,previous=0):
    from multiprocessing import Pool
    existing=[]
    if previous:
        prior=read(f'parquet-c6-pentagon-stations-{previous}.json.gz')
        existing=list(map(tuple,prior['excluded']))
        todo=[(i,previous,maxn) for i,r in prior['kept'] if set(r)-{'corner-Z'}]
        existing.extend((i,previous) for i,r in prior['kept'] if set(r)=={'corner-Z'})
    else:
        todo=[(i,64,maxn) for i in range(64)]
    with Pool(workers) as p:
        data=p.map(segment,todo,chunksize=1)
    excluded=sorted(existing+[b for a,_ in data for b in a])
    kept=sorted(b for _,a in data for b in a)
    verify_partition(excluded+[(i,maxn) for i,_ in kept])
    save(OUT/f'parquet-c6-pentagon-stations-{maxn}.json.gz',dict(excluded=excluded,kept=kept,maximum=maxn))
    print(len(kept),kept[:15],kept[-10:])

if __name__=='__main__':
    import sys
    run(*map(int,sys.argv[1:]))
