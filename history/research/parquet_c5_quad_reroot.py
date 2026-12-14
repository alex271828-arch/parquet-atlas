"""Physical re-marking of Q932.2, using whole face words and all observed seed hinges."""
from collections import defaultdict,Counter
from functools import cache
from itertools import product
from parquet_c5_quad_growth import *
from parquet_c5_anchored_five import FIVE,sections,point,chain,quad_domain,boundary_transfer
from parquet_c5_open_arcs import cyclic,oriented_rings,at_corner,exterior
from parquet_c5_witnesses import canonical
from parquet_rim10_search_topology import fold
from parquet_layer_links import fold_cosine
from parquet_gj_angle_checks import fold_cosine as trifold
from parquet_trivalent_survey import move_pattern
from parquet_octagon_layers import orbit
from parquet_belt_symmetry import belt_symmetries
from parquet_sixty_single_quad_lazy import angular_menu,candidate

N=932
J=2
row=load(BASE)['rows'][N-1]
rr=tuple(map(tuple,row['ring']))
words=tuple(tuple(map(tuple,w)) for w in row['layers'][J-1])
def seed():return encode(first_disk(dict(edge_words=words[0],corner_words=words[1]),frames(N),SEED))
def inspect(s):
    fwd=defaultdict(dict); bwd=defaultdict(dict);fw=defaultdict(dict);bw=defaultdict(dict)
    for f in s.facets:
        n=len(f.word)
        for j,v in enumerate(f.ring):
            a,b=f.ring[j-1],f.ring[(j+1)%n];w=f.word[j:]+f.word[:j]
            fwd[v][a]=b,w[0];bwd[v][b]=a,w[0]
            fw[v][a]=b,w;bw[v][b]=a,w
    obs=[]
    for f in s.facets[1:]:
        if f.word!=SEED:continue
        vs=f.ring;ans=None;facts=[];byword=[]
        for j,v in enumerate(vs):
            obs0=exterior(v,vs[j-1],vs[(j+1)%5],fwd,bwd);facts.append(obs0)
            byword.append(exterior(v,vs[j-1],vs[(j+1)%5],fw,bw))
            hit=at_corner('P',j,*obs0,())
            ans=hit if ans is None else ans&hit
        options=[r for i,r in enumerate(oriented_rings('P')) if ans & (1<<i)]
        vals={}
        for j,v in enumerate(vs):
            v1=vs[(j+1)%5]
            if (v1,v) in s.halfedges:
                m=s.halfedges[v1,v][0];vals[j]=fold(f.normal,s.facets[m].normal)
        options=[r for r in options if fit(r,tuple(vals.items()))]
        obs.append((f,options,byword,vals))
    return obs
@cache
def fit(r,kv):
    ed=dict(kv);change=True
    def add(j,x):
        nonlocal change
        j%=5;h=fold_id(x)
        if j in ed:return ed[j]==h
        ed[j]=h;change=True;return True
    while change:
        change=False
        for j,f in enumerate(r):
            if len(f)==2:
                if not add(j,trifold(5,*f[::-1])) or not add(j-1,trifold(5,*f)):return False
            elif len(f)==3:
                for i,k,fan in (((j-1)%5,j,f),(j,(j-1)%5,f[::-1])):
                    if i not in ed:continue
                    x=fold_cosine(ed[i]);l,h=quad_domain(5,fan)
                    if not REAL.lt(l,x) or not REAL.lt(x,h) or not add(k,boundary_transfer(5,fan,x)):return False
            elif j in ed and (j-1)%5 in ed:
                if not point(ed[(j-1)%5],ed[j]):return False
    # A remaining edge between two pentavalent endpoints is free within both strict sections.
    for j in range(5):
        if j not in ed and (j-1)%5 in ed and (j+1)%5 in ed and r[j]==r[(j+1)%5]==FIVE:
            if not chain(ed[(j-1)%5],(),ed[(j+1)%5]):return False
    return True
@cache
def rendered():
    fs=seed();s=IntervalSurface(fs)
    f=fs[0];r=f.ring;fw=defaultdict(dict);bw=defaultdict(dict)
    for f in fs:
        for j,v in enumerate(f.ring):
            a,b=f.ring[j-1],f.ring[(j+1)%len(f.word)];w=f.word[j:]+f.word[:j]
            fw[v][a]=b,w;bw[v][b]=a,w
    stars=tuple(exterior(v,r[j-1],r[(j+1)%5],fw,bw)[0] for j,v in enumerate(r))
    # Traverse the one marked layer in every combinatorial orientation. Reflection
    # reverses each rooted face traversal while preserving its initial corner.
    root=lambda w:w[:1]+w[:0:-1]
    return tuple(tuple(tuple(root(w) for w in stars[(k-j)%5][::-1]) if sense<0 else stars[(k+j)%5]
                  for j in range(5)) for k in range(5) for sense in (-1,1))
def layerfit(o):
    return any(all(v[:len(p)]==p and (not q or v[-len(q):]==q)
                   for v,(p,q,cl) in zip(a,o)) for a in rendered())
def show(s):
    for f,opts,obs,folds in inspect(s):
        m=Counter(canonical(r) for r in opts)
        print('secondary',f.ring,'hinges',[(j,repr(fold_cosine(y))[:60]) for j,y in folds.items()],'angular',len(opts), 'max5',len([r for r in opts if FIVE in r]), 'self',layerfit(obs),flush=True)
        for r,mul in m.items():print(r,mul)
if __name__=='__main__':
    with ctx.workprec(192):show(IntervalSurface(seed()))
def possible_slots(r,obs):
    # Relative to the oriented seed, slots 0 and -1 at vertex j are
    # respectively the incoming edge face, and the outgoing face rooted at j.
    keep_b={};keep_e={}
    for i,((pre,suf,closed),f) in enumerate(zip(obs,r)):
        c={k:w for k,w in enumerate(pre)}
        for j,w in enumerate(suf):
            h=len(f)-len(suf)+j
            if h in c and c[h]!=w:return None
            c[h]=w
        for k,w in c.items():
            if k==0:idx,val=(i-1)%5,w
            elif k==len(f)-1:idx,val=i,w[-1:]+w[:-1]
            else:
                keep_b[i,k-1]=w;continue
            if idx in keep_e and keep_e[idx]!=val:return None
            keep_e[idx]=val
    return keep_b,keep_e

def shade_second(s,depth):
    from parquet_c5_five_rims import stations,tip_hinges,spokes,cyclic_choices,ADJACENT,arb
    (fac,opts,obs,folds),=inspect(s)
    r,=[r for r in opts if FIVE in r]
    slots=possible_slots(r,obs);assert slots is not None
    bs,es=slots
    pos=[(i,h) for i,f in enumerate(r) for h in range(len(f)-2)]
    rows=stations(r)
    filtered=[]
    for j,((i,h),rrr) in enumerate(zip(pos,rows)):
        q=(j+1)%len(pos)
        filtered.append([(b,e,c,v) for b,e,c,v in rrr if b==bs.get((i,h),b) and c==bs.get(pos[q],c)
                         and (not e or e==es.get(i,e))])
    ed=folds.copy()
    for j in [0,1,4]:
        for i,k,f in (((j-1)%5,j,r[j]),(j,(j-1)%5,r[j][::-1])):
            if i in ed:ed[k]=fold_id(boundary_transfer(5,f,fold_cosine(ed[i])))
    missing,=set(range(5))-ed.keys();m=missing
    assert r[m]==r[(m+1)%5]==FIVE and ed[(m-1)%5]==ed[(m+1)%5]
    windows=sections(ed[(m-1)%5])
    def bands(lo,hi):
        edges=[ball(fold_cosine(ed[j])) if j!=m else lo.union(hi) for j in range(5)]
        hs=[]
        for i,f in enumerate(r):
            h=tip_hinges(edges[i-1],edges[i]) if f==FIVE else spokes(5,f,edges[i-1],edges[i])
            if h is None:return False
            hs.extend(v.intersection(arb(0,1)) for v in h)
        return cyclic_choices(filtered,((0,1),),hs,WORDS,LABELS,ADJACENT,False)
    pieces=[];live=[];count=Counter()
    for a,b in windows:
        l,h=map(lambda id:ball(fold_cosine(id)),(a,b))
        def seek(k,n):
            count['tested']+=1
            p,q=l+(h-l)*k/n,l+(h-l)*(k+1)/n
            if not bands(p,q):pieces.append((k,n));return
            if n==2**depth:live.append((k,n));return
            seek(k*2,n*2);seek(k*2+1,n*2)
        seek(0,1)
    return dict(ring=r,pinned={k:exact_expression(fold_cosine(h)) for k,h in ed.items()},sections=[tuple(exact_expression(fold_cosine(i)) for i in x) for x in windows],slots=([list(k)+[w] for k,w in bs.items()],es),statistics=dict(count),excluded=pieces,live=live)

def self_pair():
    from parquet_rim10_search_links import vector
    from parquet_rim10_search_topology import rotation
    from parquet_rim8_frames import vector_id,neg
    from parquet_layer_links import dot,cross
    root=seed();s=IntervalSurface(root);dest_ring=next(f for f in root[1:] if f.word==SEED)
    report=[];valid=[]
    for phase,sgn in product(range(5),(1,-1)):
        source=root[0];ns,nt=vector(source.normal),vector(dest_ring.normal)
        us=vector(source.directions[phase]);ut=vector(dest_ring.directions[0]) if sgn==1 else neg(vector(dest_ring.directions[-1]))
        vs,vt=cross(ns,us),cross(nt,ut)
        @cache
        def trans(k):
            x=vector(k);a,b,c=dot(x,us),sgn*dot(x,vs),dot(x,ns)
            return vector_id(tuple(a*h+b*j+c*k for h,j,k in zip(ut,vt,nt)))
        # Preserve outward normals under reflection and restore positive boundary order.
        from parquet_rim10_search_topology import Facet
        overlay=[]
        for f in root:
            ds=tuple(map(trans,f.directions));rr,word=f.ring,f.word
            if sgn==-1:
                ds=tuple(vector_id(neg(vector(d))) for d in ds[-2::-1]+ds[-1:])
                rr,word=rr[::-1],word[::-1]
            overlay.append(Facet(rr,word,trans(f.normal),ds))
        assert overlay[0].normal==dest_ring.normal
        adjacent={(f.ring[j],f.ring[(j+1)%len(f.ring)]):(f,j) for f in overlay for j in range(len(f.ring))}
        sk=s
        try:
            while True:
                changed=False
                for f in overlay:
                    if f.normal not in sk.by_normal:continue
                    g=sk.by_normal[f.normal];k=rotation(g,f.word,f.directions)
                    if k is None:raise Invalid('incompatible coincident face')
                    for j,(a,b) in enumerate(zip(f.ring,f.ring[1:]+f.ring[:1])):
                        if (b,a) not in adjacent:continue
                        wanted,idx=adjacent[b,a];u,v=g.ring[(k+j)%len(g.ring)],g.ring[(k+j+1)%len(g.ring)]
                        if (v,u) in sk.halfedges:
                            actual=sk.facets[sk.halfedges[v,u][0]]
                            if actual.normal!=wanted.normal:raise Invalid('prescribed neighbour differs')
                            continue
                        if (u,v) not in sk.starts:raise Invalid('missing prescribed boundary edge')
                        w,ds=wanted.word,wanted.directions
                        fs=sk.advance((u,v),(wanted.normal,w[idx:]+w[:idx],ds[idx:]+ds[:idx]))
                        sk=IntervalSurface(fs);changed=True;break
                    if changed:break
                if not changed:break
            assert all(f.normal in sk.by_normal for f in overlay)
            report.append((phase,sgn,'assembled',len(sk.facets)));valid.append(sk.facets)
        except Invalid as exc:report.append((phase,sgn,str(exc)))
    return report,valid
