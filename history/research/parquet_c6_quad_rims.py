"""Grow one collar on every nonuniform-three-sector continuous hexagon ring.

Enumerate consecutive whole-face assignments as station triples. Keep
one turn of the six-cycle only if every boundary vertex, shared rim edge
and opposite end of the next spoke admits a continuation on its fold box.
"""
import gc
from fractions import Fraction
from functools import cache
from itertools import product
from flint import ctx,arb,fmpq
from parquet_c6_quad import LABELS
from parquet_layer_links import angle,dot
from parquet_octagon_33_rim import known_chain
from parquet_c8_anchored import layer_word_domains
from parquet_hp_outer import ball,spokes
from parquet_hp_window import boundary_transfer
from parquet_sixty_44444_belts import exact
from parquet_sixty_44444_intervals import transfer as interval_step
from parquet_z_4444_isolated_rim import rim_types
from parquet_z_4444_continuous_cover import obligations
from parquet_z_3344_paired_anchors import save
from parquet_belt_symmetry import belt_symmetries
from parquet_octagon_layers import orbit
from parquet_z_trivalent_totals import read,OUT
from parquet_z_trivalent import RETIRED
from parquet_face_domains import get_catalogue
CAT=get_catalogue(RETIRED|{(n,)*n for n in (8,10,12,16,20)})
TRI=(3,3,3)
WORDS=tuple(sorted({(n,)*n for n in LABELS}|{w[j:]+w[:j] for w in ((3,3,6,6),(3,6,3,6)) for j in range(4)}))
ADJACENT={w[:2] for w in WORDS}
def tuple_tree(x):return tuple(map(tuple_tree,x)) if isinstance(x,list) else x
def cut_words(e,b,c,i,size=6):
    h=(i+1)%size;g=2*i+1
    v=[((k,),()) for k in b[2:-1]]
    if e==TRI:
        return tuple(v+[((b[-1],3,c[1]),(g,2*h))])
    v.append(((b[-1],e[-1]),(g,)))
    v.extend(((k,),()) for k in e[-2:2:-1])
    v.append(((e[2],c[1]),(2*h,)))
    return tuple(v)

@cache
def max_gap(word):
    budget=2-sum(map(angle,word))
    if budget>1 or budget<=0:return None
    # Strict positive curvature bounds the sum of the missing sectors.
    # At most two more sectors can fit when at most pi radians remain.
    sums=[angle(a) for a in LABELS]+[angle(a)+angle(b) for a,b in product(LABELS,repeat=2)]
    return max((s for s in sums if s<budget),default=Fraction(0))

def gap_possible(word,hs):
    limit=max_gap(word)
    if limit is None:return True
    limit_cos=arb.cos_pi_fmpq(fmpq(limit.numerator,limit.denominator))
    rays=known_chain(word,hs)
    return not dot(rays[0],rays[-1])<limit_cos

class Station:
    def __init__(self,row):
        self.r=tuple(map(tuple,row['ring']))
        assert row['offset']==0 and row['status']=='interval'
        self.lo,self.hi=map(lambda w:exact(tuple_tree(w)),row['domain'])
        self.breakpoints={}
        self.group=belt_symmetries((6,)*6,self.r)
        es,bs=layer_word_domains(self.r,CAT)
        self.rows=[[(b,e,c,cut_words(e,b,c,i)) for b,e,c in product(bs[i],es[i],bs[(i+1)%6])] for i in range(6)]
        # Check the factorization against the independent full-rim traversal.
        for flag in (0,-1):
            e=tuple(k[flag] for k in es);b=tuple(k[flag] for k in bs)
            assert sum((cut_words(e[i],b[i],b[(i+1)%6],i) for i in range(6)),())==tuple(rim_types(e,b))
    def edges(self,t):
        if t not in self.breakpoints:
            x=self.lo+(self.hi-self.lo)*t.numerator/t.denominator
            strict=0<t<1
            z=ball(x) if strict else x
            out=[];reduced=[]
            for f in self.r:
                if reduced and reduced[-1][0]==f[::-1]:
                    _,z=reduced.pop()
                else:
                    reduced.append((f,z))
                    if strict:z=interval_step(6,f,(z,(1-z*z).sqrt()))[0]
                    else:z=boundary_transfer(6,f,z)
                out.append(z if strict else ball(z))
            assert not reduced
            self.breakpoints[t]=tuple(out)
        return self.breakpoints[t]
    def choices(self,i,n,all_choices=False):
        lo,hi=self.edges(Fraction(i,n)),self.edges(Fraction(i+1,n))
        z=tuple(a.union(b) for a,b in zip(lo,hi))
        return self.choices_at(z,all_choices)
    def choices_at(self,z,all_choices=False):
        hs=tuple(v for j,f in enumerate(self.r) for v in spokes(6,f,z[j-1],z[j]))
        return cyclic_choices(self.rows,self.group,hs,WORDS,LABELS,ADJACENT,all_choices)

def cyclic_choices(rows,group,hs,words,allowed,adjacent_labels,all_choices=False,
                   accept_words=None):
    local,edge,crown=obligations(hs,words=words,allowed=allowed,adjacent=adjacent_labels,gap_possible=gap_possible)
    def valid(path):
        return all(local(v)[2]!=() for v in path) and all(edge(a,b) for a,b in zip(path,path[1:])) and all(crown(a,b,c) for a,b,c in zip(path,path[1:],path[2:]))
    opts=[]
    for b in rows:
        q=[(v,e,u,p) for v,e,u,p in b if valid(p)]
        if not q:return []
        opts.append(q)
    k=min(range(len(opts)),key=lambda i:len(opts[i]))
    opts=opts[k:]+opts[:k]
    def join(p,q):
        return edge(p[-1],q[0]) and (len(p)==1 or crown(p[-2],p[-1],q[0])) and (len(q)==1 or crown(p[-1],q[0],q[1]))
    @cache
    def adjacent(j,v):
        b,e,c,p=opts[j][v]
        return tuple(h for h,(d,ee,f,q) in enumerate(opts[(j+1)%len(opts)]) if d==c and join(p,q))
    res=set()
    def walk(ids):
        j=len(ids)-1
        for a in adjacent(j,ids[-1]):
            if j+1<len(opts):
                if walk(ids+(a,)) and not all_choices:return True
            elif a==ids[0]:
                chain=[op[h] for op,h in zip(opts,ids)]
                p=sum((o[3] for o in chain),())
                if all(crown(p[j-1],v,p[(j+1)%len(p)]) for j,v in enumerate(p)):
                    full=chain[-k:]+chain[:-k] if k else chain
                    eb,bb=tuple(c[1] for c in full),tuple(c[0] for c in full)
                    if accept_words is not None and not accept_words(eb,bb):
                        continue
                    res.add(min(orbit((eb,bb),group)))
                    if not all_choices:return True
        return False
    for b in range(len(opts[0])):
        if walk((b,)) and not all_choices:break
    return sorted(res)
def run(job):
    row,maximum,seed=job
    with ctx.workprec(160):
        st=Station(row)
        todo=[(0,1)] if seed is None else [(i,seed['maximum']) for i in seed['undecided']]
        excluded=[] if seed is None else list(seed['excluded'])
        potential=[]
        while todo:
            i,n=todo.pop()
            possibilities=st.choices(i,n)
            gc.collect()
            if not possibilities:
                excluded.append((i,n))
            elif n==maximum:potential.append(i)
            else:todo.extend(((2*i,2*n),(2*i+1,2*n)))
    r=dict(number=row['number'],ring=row['ring'],excluded=excluded,maximum=maximum,undecided=sorted(potential))
    print(row['number'],len(excluded),len(potential),flush=True)
    return r

def census(maximum,workers,subset=(),start=0):
    if maximum<=0 or maximum&(maximum-1) or (start and (start>maximum or start&(start-1))):
        raise ValueError("Grid sizes must be increasing powers of two")
    from multiprocessing import Pool
    rr=[r for r in read('parquet-c6-quad-angular.json.gz')['rings'] if r['number']!=1 and r['status']=='interval']
    previous={}
    if start:
        import gzip,json
        for file in sorted(OUT.glob(f'parquet-c6-quad-grown-{start}*.json.gz')):
            for item in json.load(gzip.open(file)):
                if item['maximum']==start:previous[item['number']]=item
        assert all(i in previous for i in subset)
    if subset:rr=[r for r in rr if r['number'] in subset]
    with Pool(processes=workers,maxtasksperchild=1) as pool:
        d=pool.map(run,[(r,maximum,previous.get(r['number'])) for r in rr],chunksize=1)
    suffix='-'+'-'.join(map(str,subset)) if subset else ''
    save(OUT/f'parquet-c6-quad-grown-{maximum}{suffix}.json.gz',d)
if __name__=='__main__':
    import sys
    census(int(sys.argv[1]),int(sys.argv[2]),[int(x) for x in sys.argv[4:]],int(sys.argv[3]) if len(sys.argv)>3 else 0)
