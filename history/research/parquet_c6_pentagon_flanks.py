"""Extend a prescribed pentagonal station over both facets at its far apex."""
from fractions import Fraction
from itertools import product
from flint import ctx
from parquet_c6_pentagon_stations import menu,tips,T,Z,WILD,SIDE,OutsideArchive,read,OUT,spokes
from parquet_c6_quad_rims import WORDS,ADJACENT,save
from parquet_layer_links import dot
from parquet_octagon_33_rim import known_chain
from parquet_trivalent_ring import trig_ball


def gap(w,h):
    rays=known_chain(w,h)
    return dot(rays[0],rays[-1])


def flank_possible(st,i,n,letters):
    ends=[st.edges(Fraction(j,n)) for j in (i,i+1)]
    z=[a.union(b) for a,b in zip(*ends)]
    h,p=spokes(6,st.r[0],z[-1],z[0])
    def station(letter):
        if letter=='T':
            m=tips(menu((3,3,3),(h,h)),False)
            if m is WILD:return WILD
            return [((v.outerleft,v.fl),(v.outerright,v.fr)) for v in m]
        m=tips(menu((3,6),(h,)),True)
        if m is WILD:return WILD
        return [((v.outerleft,v.fl),(u.outerleft,u.fl)) for v,u in product(m,repeat=2)
                if v.right==u.outerright and v.outerright==u.right and v.fr.overlaps(u.fr)]
    def flank(at):
        # Input comes from the preceding tip. Look from the pentagonal apex
        # down its edge to this flank. Complete the link and record both
        # dihedrals on F, the facet along that pentagon edge.
        b,y=at
        w=(5,3,b);hs=(p,y);m=menu(w,hs)
        if m is WILD:return WILD
        g=gap(w,hs);found=[]
        for a,d,c,e,single in m:
            for word in WORDS:
                if word[1]!=a:continue  # F[0] is at the apex, F[1] at the flank.
                if single:
                    adj=[(v,e) for v in SIDE[b]]
                else:
                    ca,sa=trig_ball(a);cb,sb=trig_ball(c)
                    mid=(g-ca*cb)/(sa*sb)
                    adj=[(v,mid) for v in SIDE[c]]
                found.extend((word,d,neighbor,f) for neighbor,f in adj)
        return found
    def compatible(word,u,du,v,dv):
        if len(word)==3:
            return menu((u,word[2],v),(du,dv))!=()
        l=menu((u,word[-1]),(du,));r=menu((word[2],v),(dv,))
        if l==() or r==():return False
        if len(word)>4 or l is WILD or r is WILD:return True
        return any((a,b) in ADJACENT and x.overlaps(y)
                   for _,_,a,x,_ in l for b,y,_,_,_ in r)
    def join(left,right):
        if left is WILD or right is WILD:return True
        for (f,d,u,du),(g,e,v,dv) in product(left,right):
            w=(f[0],5,g[0]);hs=(d,e);m=menu(w,hs)
            if m is WILD:return True
            gap_k=gap(w,hs)
            for a,da,b,db,single in m:
                if single:
                    top=[(s[0],s[2]) for s in WORDS if s[1]==a]
                else:top=product(SIDE[a],SIDE[b])
                for v1,v2 in top:
                    if compatible(f,v1,da,u,du) and compatible(g,v2,db,v,dv):return True
        return False
    opts={}
    for c in set(letters):
        raw=station(c)
        if raw is WILD:return True
        opts[c]=[(flank(v),flank(u)) for v,u in raw]
        opts[c]=[(v,u) for v,u in opts[c] if (v is WILD or v) and (u is WILD or u)]
    return any(join(a[1],b[0]) and join(b[1],c[0]) and join(c[1],a[0])
               for a,b,c in product(*(opts[x] for x in letters)))


def cluster(lo,hi,target,denom=2**20):
    st=OutsideArchive(read('parquet-c6-quad-angular.json.gz')['rings'][127])
    data=read(f'parquet-c6-pentagon-stations-{denom}.json.gz')
    todo=[(i,denom,letters) for i,letters in data['kept'] if lo<=i<=hi]
    excluded=[];retained=[]
    while todo:
        i,n,letters=todo.pop()
        kept=[s for s in letters if flank_possible(st,i,n,s)]
        if not kept:excluded.append((i,n))
        elif n==target:retained.append((i,kept))
        else:todo.extend(((2*i,2*n,kept),(2*i+1,2*n,kept)))
    return dict(first=lo,last=hi,initial=denom,excluded=excluded,retained=sorted(retained),maximum=target)

if __name__=='__main__':
    import sys
    lo,hi,d=map(int,sys.argv[1:])
    with ctx.workprec(192):data=cluster(lo,hi,d)
    save(OUT/f'parquet-c6-pentagon-flanks-{lo}-{hi}.json.gz',data)
    print(len(data['retained']),data['retained'][:4],flush=True)
