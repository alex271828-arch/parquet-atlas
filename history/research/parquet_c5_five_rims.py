"""Whole-face and exposed-rim tests for continuous pentagon belts with a five-link.

A station is a corner-only face and the (possibly absent) edge panel before the
next corner-only face. At a five-link two consecutive stations share a spoke.
Keeping the boundary words at both ends of each station permits cyclic joining
without constructing the Cartesian product of all face assignments.
"""
from collections import Counter
from functools import cache
from itertools import product
from math import prod
from fractions import Fraction
from flint import arb,ctx
from parquet_c5_five import image,ends,reverse,endpoint_box,V,chains,rat,interval,trace,domain,step,compare,maximum,minimum,strip_domains,propagate,tip,dot,cross,trig,sin_from_cos
from parquet_c5_quad import CAT,WORDS,LABELS,ADJACENT
from parquet_c6_quad_rims import cyclic_choices,TRI
from parquet_hp_outer import spokes
from parquet_sixty_54444_belts import hinge
from parquet_z_3344_paired_anchors import save,load
from parquet_z_trivalent_totals import OUT

ANG=OUT/'parquet-c5-five-angular.json.gz'
def station_plan(r):
    slots=[];offs=0
    for i,f in enumerate(r):
        for j,l in enumerate(f[1:-1]):
            e=CAT.edge_words(f[-1],r[(i+1)%5][0]) if j==len(f)-3 else ((),)
            slots.append((CAT.corner_words(l),e,offs+j,offs+j+1))
        offs+=len(f)-1
    return slots

def cut(b,e,c,h,k):
    v=[((l,),()) for l in b[2:-1]]
    if not e:
        assert h==k
        return tuple(v+[((b[-1],c[1]),(h,))])
    if e==TRI:return tuple(v+[((b[-1],3,c[1]),(h,k))])
    return tuple(v+[((b[-1],e[-1]),(h,))]+[((l,),()) for l in e[-2:2:-1]]
                 +[((e[2],c[1]),(k,))])

def stations(r):
    slots=station_plan(r);res=[]
    for i,(bs,es,_,h) in enumerate(slots):
        cs,_,k,_=slots[(i+1)%len(slots)]
        res.append([(b,e,c,cut(b,e,c,h,k)) for b,e,c in product(bs,es,cs)])
    return res

def tip_hinges(left,right):
    if tip(left,right) is False:return
    cf,sf=trig(5,False);c,s=trig(3,False)
    w=(c,s*left,s*sin_from_cos(left))
    z=(c*cf+s*right*sf,c*sf-s*right*cf,s*sin_from_cos(right))
    u=(arb(1),arb(0),arb(0));v=(cf,sf,arb(0))
    g=dot(w,z);middle=(g-c*c)/(s*s)
    if not (-1<g and g<1):return (arb(0,1),middle,arb(0,1))
    h=(1+2*g)/(2*(1-g)*(1+g)**2)
    m=tuple((a+b)/(2*(1+g))+h.nonnegative_part().sqrt()*n for a,b,n in zip(w,z,cross(w,z)))
    return (hinge(u,m,3,3),middle,hinge(m,v,3,3))

def projection(path,bits=13):
    ds=strip_domains(path);a,b=ds[0]
    den=2**bits
    def sign(q,upper):
        x=rat(Fraction(q,den));ls=compare(x,a);rs=compare(b,x)
        if ls<0:return 1
        if rs<0:return -1
        lo,hi=propagate(path,ds,x,x)[-1]
        return compare(hi if upper else lo,x)
    def bisect(upper):
        l,h=-den,den
        while h-l>1:
            q=(l+h)//2;s=sign(q,upper)
            if s>0:l=q
            elif s<0:h=q
            else:return q,q
        return l,h
    return (Fraction(bisect(False)[0],den),Fraction(bisect(True)[1],den))

class Belt:
    def __init__(self,r):
        self.r=r;self.stations=stations(r);self.chain=chains(r)
        assert r[0]==V
        self.v=[i for i,f in enumerate(r) if f==V]
        self.domain=[projection(tuple((5,f) for f in r[i+1:]+r[:i+1])) for i in self.v]
        self.cache={}
    def hinges(self,cell,one_interval=None):
        parts=[]
        for j,(k,n) in enumerate(cell):
            lo,hi=self.domain[j]
            d=(hi-lo)/n
            parts.append((lo+k*d,lo+(k+1)*d))
        if one_interval is not None:
            assert len(parts)==1
            parts[0]=one_interval
        # A cut on one five-link also restricts both neighboring coordinates.
        # Round outward after every cut to keep expression degrees bounded.
        def path_range(p,lo,hi):
            if p:
                a,b=domain(p)
                lo,hi=maximum(lo,a),minimum(hi,b)
                if compare(lo,hi)>0:return
            x,y=trace(p,lo),trace(p,hi)
            return tuple(zip(y,x)) if len(p)%2 else tuple(zip(x,y))
        def constraint(j,k):
            p=self.chain[j]
            a,b=parts[j];c,d=parts[k]
            tracej=path_range(p,rat(a),rat(b))
            if tracej is None:return False
            l,h=tracej[-1]
            vertex=(5,V)
            pl,ph=ends(vertex)
            l,h=maximum(l,pl),minimum(h,ph)
            if compare(l,h)>0:return False
            gh=image(vertex,l,True);gl=image(vertex,h,False)
            e,f=maximum(gl,rat(c)),minimum(gh,rat(d))
            if compare(e,f)>0:return False
            c,d=max(c,endpoint_box(e,18)[0]),min(d,endpoint_box(f,18)[1])
            parts[k]=c,d
            dl,dh=image(vertex,rat(d),False),image(vertex,rat(c),True)
            l,h=maximum(dl,l),minimum(dh,h)
            if compare(l,h)>0:return False
            backwards=path_range(tuple(reverse(f) for f in p[::-1]),l,h)
            if backwards is None:return False
            lo,hi=backwards[-1]
            a,b=max(a,endpoint_box(lo,18)[0]),min(b,endpoint_box(hi,18)[1])
            if a>b:return False
            parts[j]=a,b
            return True
        if len(self.v)>1:
            for turn in range(3):
                previous=parts[:]
                for j in range(len(self.v)):
                    if not constraint(j,(j+1)%len(self.v)):return
                if previous==parts:break
        es=[None]*5
        for j,(lo,hi) in enumerate(parts):
            key=j,lo,hi
            if key not in self.cache:
                paired=path_range(self.chain[j],rat(lo),rat(hi))
                if paired is None:return
                self.cache[key]=[interval(a).union(interval(b)) for a,b in paired]
            for i,q in enumerate(self.cache[key]):es[(self.v[j]+i)%5]=q
        hs=[]
        for i,f in enumerate(self.r):
            l,h=es[i-1],es[i]
            values=tip_hinges(l,h) if f==V else spokes(5,f,l,h)
            if values is None:return
            hs.extend(v.intersection(arb(0,1)) for v in values)
        return hs
    def run(self,total_splits):
        first=tuple((0,1) for _ in self.v)
        todo=[(first,0)];open_cells=[];cnt=Counter()
        while todo:
            cell,d=todo.pop()
            hs=self.hinges(cell);cnt['tested']+=1
            if hs is None:cnt['angular']+=1;continue
            if not cyclic_choices(self.stations,((0,1),),hs,WORDS,LABELS,ADJACENT,False):
                cnt['rim']+=1;continue
            if d==total_splits:open_cells.append(cell);continue
            axis=d%len(cell);k,n=cell[axis]
            todo.extend((cell[:axis]+((2*k+j,2*n),)+cell[axis+1:],d+1) for j in (0,1))
        return dict(statistics=cnt,open_cells=open_cells,projection=[[str(z) for z in q] for q in self.domain])

def data():
    return [tuple(map(tuple,row['ring'])) for row in load(ANG) if row['status']=='strict']

def worker(job):
    i,r,depth=job
    with ctx.workprec(128):
        j=r.index(V);b=Belt(r[j:]+r[:j])
        return dict(number=i,ring=r,offset=j,**b.run(depth))

def run(workers,depth,ids):
    from multiprocessing import Pool
    rs=data()
    jobs=[(i,r,depth) for i,r in enumerate(rs,1) if not ids or i in ids]
    dest=OUT.parent/'tmp'/f'parquet-c5-five-rims-coupled-{depth}'
    dest.mkdir(exist_ok=True,parents=True)
    jobs=[v for v in jobs if not (dest/f'{v[0]}.json.gz').exists()]
    with Pool(workers,maxtasksperchild=10) as p:
        for row in p.imap_unordered(worker,jobs,chunksize=1):
            save(dest/f"{row['number']}.json.gz",row)
            print(row['number'],len(row['open_cells']),row['statistics'],flush=True)
    if not ids:
        out=[load(dest/f'{i}.json.gz') for i in range(1,len(rs)+1)]
        save(OUT/f'parquet-c5-five-rims-coupled-{depth}.json.gz',out)
        print(Counter((r.count(V),bool(row['open_cells'])) for r,row in zip(rs,out)))

if __name__=='__main__':
    import sys
    run(int(sys.argv[1]),int(sys.argv[2]),set(map(int,sys.argv[3:])))
