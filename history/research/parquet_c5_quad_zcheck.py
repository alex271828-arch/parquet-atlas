"""Use every observed hinge of each trapezoid before constructing far-away exact vectors."""
from collections import defaultdict
from functools import cache
from parquet_c5_quad import *
from parquet_c5_quad_growth import *
from parquet_z_4444_reroot_pilot import exterior
from parquet_z_degree_five_reroot import partial_fit,degree_word,reflect
from parquet_z_trivalent import FACE
from parquet_z_trivalent_totals import read
from parquet_layer_links import fold_cosine
from parquet_rim10_search_topology import fold
from parquet_mixed_chains import quad_step,Undecided
@cache
def book():
    fives=read('parquet-z-degree-five-angular.json')
    rs={tuple(map(tuple,v['ring'])) for p in fives['patterns'] for v in p['rows'] if v['status']=='strict'}
    rs.update(tuple(map(tuple,v['sectors'])) for v in read('parquet-z-4444-belts.json')['belts'])
    return {r for a in rs for r in (a,reflect(a)) if all(x in LABELS for w in r for x in w)}
@cache
def match(j,p,q,closed):
    return frozenset(r for r in book() if len(r[j])>=len(p)+len(q) and (not closed or len(r[j])==len(p)+len(q))
                     and r[j][:len(p)]==p and (not q or r[j][-len(q):]==q))
@cache
def angular(r,hs):
    if not hs:return True
    pairs=dict(hs);j=next(iter(pairs));b=ball(fold_cosine(pairs[j]))
    if 5 in degree_word(r):
        if 3 not in degree_word(r) and not (set(pairs)&{0,1,3}):return True
        return partial_fit(r,hs)
    for l in range(1,5):
        i=(j+l)%4
        lo,hi=quad_domain(FACE[i],r[i])
        if b<ball(lo) or b>ball(hi):return False
        try:q=quad_step(FACE[i],r[i],(b,(1-b*b).nonnegative_part().sqrt()),False)
        except Undecided:return True
        if q is None:return False
        b=q[0]
        if i in pairs and not b.overlaps(ball(fold_cosine(pairs[i]))):return False
    return True

def witness(s):
    fwd=defaultdict(dict);back=defaultdict(dict)
    for f in s.facets:
        for i,v in enumerate(f.ring):
            a,b=f.ring[i-1],f.ring[(i+1)%len(f.ring)]
            fwd[v][a]=b,f.word[i];back[v][b]=a,f.word[i]
    marks=[]
    for j,f in enumerate(s.facets):
        if len(f.word)!=4 or set(f.word)!={3,6}:continue
        for shift in range(4):
            if f.word[shift:]+f.word[:shift]==FACE:break
        else:continue
        vs=f.ring[shift:]+f.ring[:shift]
        rings=frozenset.intersection(*(match(i,*exterior(v,vs[i-1],vs[(i+1)%4],fwd,back)) for i,v in enumerate(vs)))
        hinges=[]
        for i,v in enumerate(vs):
            q=s.halfedges.get((vs[(i+1)%4],v))
            if q:hinges.append((i,fold(f.normal,s.facets[q[0]].normal)))
        fitted=[r for r in rings if angular(r,tuple(hinges))]
        marks.append((j,len(rings),len(fitted)))
        if not fitted:return True,marks
    return False,marks
if __name__=='__main__':
    from parquet_c5_quad_deep import robust
    import parquet_c5_quad_growth as g
    import sys
    def walk(s,v,words):
        if witness(s)[0]:return next(iter(s.starts)),()
        return robust(s,v,words)
    n=932; j=2
    e,b=(tuple(map(tuple,v)) for v in load(BASE)['rows'][n-1]['layers'][j-1])
    fs=encode(first_disk(dict(edge_words=e,corner_words=b),frames(n),SEED));print('root',witness(IntervalSurface(fs)),flush=True)
    g.pivot=walk
    if len(sys.argv)>1:print(search((n,j,load(BASE)['rows'][n-1]['layers'][j-1],int(sys.argv[1]),4000)))
