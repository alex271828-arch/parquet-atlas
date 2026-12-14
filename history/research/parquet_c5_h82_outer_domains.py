"""Intersect the fold boxes of neighboring Z words on the five basal H82 edges.

Each still-unaccounted body realizes one common five-tuple of basal fold cosines.
We retain the whole visible word and all its correlated basal fold coordinates
when matching the Z residual. Representatives of both orientations are included.
The coarsened cosine bins over-cover contacts at endpoints.
"""
import argparse
import csv
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product

from flint import arb,ctx
from parquet_c5_five import tip
from parquet_c5_h82_next_z_words import OUT, PENTAGON, load, patch, projected, rotate
from parquet_small_z_exterior_partners import rays, index_edges, bounds
from parquet_small_z_five_growth import basal_cosines, hinges


def audit_known():
    maps = {}
    for name in ('models','census','opening-residual','3355-rect-new-maps','3355-prism-family',
                 '3355-johnson-caps','3355-pyramid-ends'):
        part = load(OUT/f'parquet-small-z-{name}.json.gz')
        maps.update(part['maps' if name=='models' else 'new_maps'])
    matches = set()
    n_pent = 0
    for key, data in maps.items():
        incident = defaultdict(list)
        polygons = []
        for verts, labels in data['faces']:
            if len(verts)==5:
                polygons.append(verts)
            for v, label in zip(verts,labels):
                incident[v].append(label)
        n_pent += bool(polygons)
        if any(all(sorted(incident[v])==[3,3,3,3,5] for v in poly) for poly in polygons):
            matches.add(key)
    assert (len(maps),n_pent,len(matches))==(6182,5949,0)


def make_masks(n):
    N=n**5
    unit=[[] for _ in range(5)]
    all_bits=(1<<N)-1
    for i in range(5):
        width=n**i
        component=all_bits//((1<<(width*n))-1)*((1<<width)-1)
        unit[i] = [component<<(width*b) for b in range(n)]
    @lru_cache(maxsize=None)
    def interval(i, low, high):
        return sum(unit[i][b] for b in range(low,high+1))
    def product_mask(entries):
        mask=all_bits
        for i,l,h in entries:
            mask &= interval(i,l,h)
        return mask
    return all_bits, product_mask


def run(filename, n):
    assert n>=2 and (n&(n-1))==0
    allbits, rect = make_masks(n)
    front=load(OUT/'parquet-small-z-3355-cap-frontier.json.gz')['frontier']
    rings=load(OUT/'parquet-small-z-census.json.gz')['belts']
    fine=load(OUT/'parquet-small-z-new-second.json.gz')['belts']
    lower=load(OUT/'parquet-small-z-five-growth.json.gz')['records']
    @lru_cache(maxsize=None)
    def cols(k, box):
        ring=tuple(map(tuple,rings[k]['ring']))
        spec=fine.get(k,lower.get(k))
        data=tuple(map(tuple,spec['boxes'][box]))
        edges=basal_cosines(ring,data)
        spokes=hinges(ring,data)
        if edges is None or spokes is None:
            return [(0,n-1)]*(4+sum(len(v)-1 for v in ring))
        output=[]
        for v in [*edges,*spokes]:
            a,b=bounds(v)
            # Outward rounding to integer grid -65536 .. 65536.
            lo=max(0,((a+65536)*n-1)//131072)
            hi=min(n-1,((b+65536)*n)//131072)
            assert 0<=lo<=hi<n
            output.append((lo,hi))
        return output
    tables=[defaultdict(int) for _ in range(15)]
    @lru_cache(maxsize=None)
    def folded(k, box_mask, target):
        boxes=set()
        for b in range(box_mask.bit_length()):
            if box_mask>>b&1:
                angles=cols(k,b)
                boxes.add(tuple((i,*angles[j])for i,j in target))
        out=0
        for box in boxes:out|=rect(box)
        return out
    for k,items in front.items():
        r=tuple(map(tuple,rings[k]['ring']))
        for code,locations in items.items():
            if '5' not in code:continue
            faces=patch(r,code)
            for p,(vs,w) in enumerate(faces):
                if w!=PENTAGON or projected(faces,p,0) is None:continue
                lookup=dict(index_edges(r,rays(faces,0,(0,1,2,3))))
                for fs in (faces,[(v[::-1],s[::-1])for v,s in faces]):
                    for shift in range(5):
                        origin,template=projected(fs,p,shift)
                        v=rotate(fs[p][0],shift)
                        target=tuple((i,lookup[e])for i in range(5)
                                     if (e:=frozenset((v[i],v[(i+1)%5]))) in lookup)
                        assert 2<=len(target)<=3
                        tables[origin][template]|=folded(k,locations,target)
    # Test A or Z simultaneously. Only forced Z slots restrict the tuple.
    rows=list(csv.DictReader(open(filename)))
    rootmask=allbits
    cells=[arb((2*i+1-n,-(n.bit_length()-1)),(1,-(n.bit_length()-1)))for i in range(n)]
    forbid=[(i,j) for i,j in product(range(n),repeat=2)if tip(cells[i],cells[j]) is False]
    for i in range(5):
        for a,b in forbid:
            rootmask &= ~rect((((i-1)%5,a,a),(i,b,b)))
    print('cyclic_triples,fold_domain_nonempty')
    result=Counter()
    for row in rows:
        word=row['cyclic_triples']
        if row['z_word_domains_nonempty']!='1': continue
        domains=tuple(int(x,16) for x in row['domains'])
        masks=rootmask
        for s,d in enumerate(domains):
            if d & 3:continue
            keep=0
            for pattern,bits in tables[s].items():
                if all(t<0 or domains[i] & (1<<t) for i,t in enumerate(pattern)):
                    keep|=bits
            masks &= keep
            if not masks:break
        print(word,int(bool(masks)),sep=',')
        result[bool(masks)]+=1
    import sys
    print('survivors',result,'basal corner cell rejects',len(forbid),'of',n*n,file=sys.stderr)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source')
    parser.add_argument('--grid',type=int,default=8)
    args=parser.parse_args()
    audit_known()
    with ctx.workprec(144):
        run(args.source,args.grid)
