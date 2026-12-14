"""Grow supporting outer facets in a common spatial frame over a leg-fold box.

An exterior face normal must support all already known incident rays. Its
new boundary rays must be in every old incident supporting half-space. A
strictly interior point of the normal cone at an old vertex cannot be an
outer facet normal. Impose these constraints while joining the whole collar.
"""
from collections import defaultdict,Counter
from concurrent.futures import ProcessPoolExecutor,as_completed
from fractions import Fraction
from functools import cache
from itertools import combinations
from flint import arb,ctx
from parquet_layer_links import dot,cross
from parquet_trivalent_ring import trig_ball
from parquet_z_3443_layers import glued_patch
from parquet_z_4444_reroot_pilot import DUMMY_SPOKES
from parquet_z_4444_continuous_cover import RimCover
from parquet_z_3344_paired_anchors import load,save
from parquet_z_trivalent_totals import OUT
from parquet_z_trivalent import FACE
from parquet_c5_quad import WORDS
from parquet_smallz_four_growth import consistent,menu

def mix(a,x,b,y):return tuple(a*t+b*u for t,u in zip(x,y))
def neg(x):return tuple(-v for v in x)
def turn(n,d,k):
    c,s=trig_ball(k)
    return mix(-c,d,s,cross(n,d))

def directions(n,d,w):
    dirs=[d]
    for k in w[1:]:
        dirs.append(turn(n,dirs[-1],k))
    return dirs

def neighbor(n,d,h):
    return mix(-h,n,(1-h*h).nonnegative_part().sqrt(),cross(n,d))

@cache
def topology(p,c):
    fs,_=glued_patch(p,c,DUMMY_SPOKES)
    assert len(fs)==9
    result=[(tuple(fs[0].ring),FACE)]
    outline=[]
    for i,(panel,wedge) in enumerate(zip(fs[1::2],fs[2::2])):
        k=panel.ring.index((i+1)%4)
        vs=tuple(panel.ring[k:]+panel.ring[:k])
        w=tuple(panel.word[k:]+panel.word[:k])
        assert vs[:2]==((i+1)%4,i) and wedge.ring[0]==i
        result.extend([(vs,w),(tuple(wedge.ring),tuple(wedge.word))])
        outline.extend(wedge.ring[2:])
        outline.extend(vs[3:])
    assert len(set(outline))==len(outline)
    return result,outline

class Polar:
    def __init__(self,ring,es,p,c):
        fs,self.rim=topology(p,c)
        z=arb(0);one=arb(1);n=(z,z,-one);d=(one,z,z)
        self.ns=[];self.rays=defaultdict(list);self.inc=defaultdict(list);self.he={}
        def facet(vs,w,n,d):
            i=len(self.ns);self.ns.append(n)
            for a,b,u in zip(vs,vs[1:]+vs[:1],directions(n,d,w)):
                self.he[a,b]=(n,u)
                self.rays[a].append(u);self.rays[b].append(neg(u))
                self.inc[a].append(i)
        facet(*fs[0],n,d)
        ext=directions(n,d,FACE)
        for i,old in enumerate(ext):
            first=neg(old);nn=neighbor(n,first,es[i])
            facet(*fs[2*i+1],nn,first)
        for i in range(4):
            vs,w=fs[2*i+2]
            a=neg(self.he[vs[1],i][1]);b=self.he[i,vs[-1]][1]
            sn=trig_ball(w[0])[1];nn=tuple(t/sn for t in cross(a,b))
            facet(vs,w,nn,a)
        for i,a in enumerate(self.rim):
            b=self.rim[(i+1)%len(self.rim)]
            assert (a,b) in self.he and (b,a) not in self.he
        cones=[]
        triples={t for inc in self.inc.values() for t in combinations(sorted(inc),3)}
        for i,j,k in triples:
            x,y,z=(self.ns[t] for t in (i,j,k))
            planes=(cross(x,y),cross(y,z),cross(z,x))
            det=dot(planes[0],z)
            if det>0:cones.append(planes)
            if det<0:cones.append(tuple(map(neg,planes)))
        self.cones=cones
        self.cached={}
    def support(self,i,w,l,r):
        if l is None and r is None:return True
        key=i,w,id(l),id(r)
        if key in self.cached:return self.cached[key]
        h=l if r is None else r if l is None else l.intersection(r)
        a,b=self.rim[i],self.rim[(i+1)%len(self.rim)]
        n,old=self.he[a,b];d=neg(old);nn=neighbor(n,d,h);s=cross(nn,d)
        ca,sa=trig_ball(WORDS[w][0]);cb,sb=trig_ball(WORDS[w][1])
        ra=mix(-ca,d,sa,s);rb=mix(cb,d,sb,s)
        keep=not(any(dot(self.ns[j],ray)>0 for v,ray in ((a,ra),(b,rb)) for j in self.inc[v])
                 or any(dot(nn,u)>0 for v in (a,b) for u in self.rays[v])
                 or any(all(dot(nn,edge)>0 for edge in tri) for tri in self.cones))
        self.cached[key]=keep
        return keep

def run(job):
    spec,rows=job;b=spec['belt'];ring=tuple(map(tuple,spec['sectors']))
    with ctx.workprec(160):
        cover=RimCover(ring,spec['open_leg_cosine'])
        by_cell=defaultdict(list);desc={};kept=defaultdict(list);stats=Counter()
        for r in rows:
            desc[r['orbit']]=(tuple(map(tuple,r['edge_words'])),tuple(map(tuple,r['corner_words'])),
                              tuple((tuple(w),tuple(h)) for w,h in r['rim']))
            for j in r['bins']:by_cell[j].append(r['orbit'])
        for i,orbits in by_cell.items():
            lo,hi=Fraction(i,1024),Fraction(i+1,1024)
            es=[a.union(b) for a,b in zip(cover.endpoint(lo),cover.endpoint(hi))]
            hs=cover.hinges(lo,hi)
            @cache
            def get(v):return menu(v,hs)
            for orbit in orbits:
                p,c,rim=desc[orbit]
                slab=Polar(ring,es,p,c)
                v=consistent(rim,get,slab.support)
                stats[v]+=1
                if v!='inconsistent':kept[orbit].append(i)
        return dict(belt=b,stats=stats,layers=[dict(r,bins=sorted(kept[r['orbit']])) for r in rows])

def main():
    src=load(OUT/'parquet-smallz-4444-growth-1024.json.gz')['belts']
    specs={r['belt']:r for r in load(OUT/'parquet-c5-z-roots.json.gz')['all_four_angular']}
    folder=OUT.parent/'tmp'/'parquet-smallz-four-polar'
    folder.mkdir(exist_ok=True)
    jobs=[(specs[b['belt']],[r for r in b['layers'] if r['bins']]) for b in src
          if any(r['bins'] for r in b['layers']) and not (folder/f"{b['belt']}.json.gz").exists()]
    with ProcessPoolExecutor(4) as pool:
        futures=[pool.submit(run,j) for j in jobs]
        for f in as_completed(futures):
            d=f.result();save(folder/f"{d['belt']}.json.gz",d)
    rows=[load(f) for f in sorted(folder.glob('*.json.gz'))]
    positive=[r for row in rows for r in row['layers'] if r['bins']]
    print(len(positive),len({r['belt'] for r in positive}),sum(len(r['bins']) for r in positive))
    save(OUT/'parquet-smallz-4444-polar.json.gz',dict(denominator=1024,belts=rows))
if __name__=='__main__':main()
