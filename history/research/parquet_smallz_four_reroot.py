"""Require one common catalogued whole layer for each visible trapezoid.

At every corner, read the partial fans in both directions until reaching
the boundary. A hypothetical new full body extends all four fans on its
marked Z by the very same (possibly reflected) residual layer.
"""
from collections import defaultdict
from functools import cache

from parquet_small_z_five_controls import marks
from parquet_small_z_shared_stars import WORDS_SORT, ID
from parquet_z_3344_paired_anchors import load
from parquet_z_trivalent import FACE
from parquet_z_trivalent_totals import OUT


def reverse(w):
    return w[:1]+w[:0:-1]

@cache
def canonical(w):
    return min(a[i:]+a[:i] for a in (w,w[::-1]) for i in range(len(a)))


class Library:
    def __init__(self,layers):
        self.at=defaultdict(int);self.degree=defaultdict(int)
        self.stars=defaultdict(int)
        for j,(r,words) in enumerate(layers):
            h=1<<j
            cursor=4
            for i,fan in enumerate(r):
                p=words[(i-1)%4];q=words[i]
                left=tuple(p[(1-k)%len(p)] for k in range(len(p)))
                end=cursor+len(fan)-2
                forward=(left,*words[cursor:end],reverse(q))
                assert tuple(w[0] for w in forward)==tuple(fan)
                for t,w in enumerate(forward):
                    self.at[i,1,t,w]|=h
                    self.at[i,-1,len(fan)-1-t,reverse(w)]|=h
                self.degree[i,len(fan)]|=h
                full=(FACE[i],*fan)
                self.stars[i,canonical(full)]|=h
                cursor=end
            assert cursor==len(words)
        self.universe=(1<<(j+1))-1

    def mask(self,fs,he,j,start,d):
        vs=fs[j][0];mask=self.universe
        pts=[vs[(start+i*d)%4] for i in range(4)]
        for i,v in enumerate(pts):
            for direction in (1,-1):
                tip=pts[(i-direction)%4]
                dest=pts[(i+direction)%4]
                sectors=0
                while tip!=dest:
                    # For positive orientation and forward fan growth the
                    # neighbor traverses (v,tip), opposite the seed dart.
                    edge=(v,tip) if d*direction==1 else (tip,v)
                    neighbor=he.get(edge)
                    if neighbor is None:
                        break
                    assert neighbor!=j
                    vr,wr=fs[neighbor]
                    t=vr.index(v)
                    step=d*direction
                    assert vr[(t+step)%len(vr)]==tip
                    w=tuple(wr[(t+step*k)%len(vr)] for k in range(len(vr)))
                    mask &= self.at.get((i,direction,sectors,w),0)
                    if not mask:return 0
                    tip=vr[(t-step)%len(vr)]
                    sectors+=1
                if tip==dest:
                    mask &= self.degree.get((i,sectors),0)
                    if not mask:return 0
        return mask

    def accepts(self,fs,he,j):
        w=fs[j][1]
        return any(self.mask(fs,he,j,k,d) for d in (-1,1) for k in range(4)
                   if tuple(w[(k+d*t)%4] for t in range(4))==FACE)


@cache
def library(filename='parquet-small-z-open-boundaries.json.gz'):
    front=load(OUT/filename)['frontier']
    five=load(OUT/'parquet-small-z-five-growth.json.gz')['records']
    rings={k:v['ring'] for k,v in five.items()}
    rings.update({'4444.'+str(b['belt']):b['sectors'] for b in load(OUT/'parquet-c5-z-roots.json.gz')['all_four_angular']})
    return Library((rings[k],tuple(WORDS_SORT[int(x)] for x in c)) for k,cs in front.items() for c in cs)


def outside(s):
    fs=[(f.ring,f.word) for f in s.facets]
    he={edge:v[0] for edge,v in s.halfedges.items()}
    return any(not library().accepts(fs,he,j)
               for j,(r,w) in enumerate(fs) if len(w)==4 and set(w)=={3,6} and w[0]!=w[2])


def verify():
    models=load(OUT/'parquet-small-z-models.json.gz')['maps']
    # A full marked map and a deleted subdisk must match its exact own
    # words, independently of which orientation supplied those words.
    counts=0
    for i,value in enumerate(models.values()):
        if i%73:continue
        fs=[(tuple(r),tuple(w)) for r,w in value['faces']]
        full=list(marks(fs,False))
        for j,(vr,wr) in enumerate(fs):
            if len(wr)!=4 or set(wr)!={3,6} or wr[0]==wr[2]:continue
            for r,w in full[:2]:
                lib=Library([(r,tuple(w))])
                for cut in (False,True):
                    sub=fs if not cut else [f for n,f in enumerate(fs) if n==j or n%3]
                    he={e:n for n,(p,_) in enumerate(sub) for e in zip(p,p[1:]+p[:1])}
                    assert lib.accepts(sub,he,sub.index((vr,wr)))
                counts+=1
            del full[:2]
        assert not full
    print('individually checked orientations',counts)


if __name__=='__main__':verify()
