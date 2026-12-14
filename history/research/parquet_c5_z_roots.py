"""Intersect the archived Z fold census with the true Pass 5 whole-face budget."""
from collections import Counter,defaultdict
from functools import reduce
from flint import ctx
from parquet_c5_quad import WORDS,LABELS,ADJACENT
from parquet_z_3344_paired_anchors import save
from parquet_z_4444_neighbor_support_cover import Cover,bits
from parquet_z_trivalent_totals import OUT,read
from parquet_z_trivalent import FACE

def allowed(r):
    return all(any(w[0]==x for w in WORDS) for f in r for x in f[1:-1]) and all((r[i-1][-1],s[0]) in ADJACENT for i,s in enumerate(r))
def allowed_layer(d):
    return all(tuple(w) in WORDS for k in ('edge_words','corner_words') for w in d[k])
def fold_dimension(d):
    # A triangular corner propagates along every neighboring four-link. Only
    # the common long-base fold between two acute five-links can stay free.
    return int(d[-2:]==[5,5]) if 3 in d else d.count(5)

def run():
    angular=read('parquet-z-degree-five-angular.json')
    pats=[]
    for p in angular['patterns']:
        d=p['degrees']
        kept=[r['ring'] for r in p['rows'] if r['status']=='strict' and allowed(r['ring'])]
        pats.append(dict(degrees=d,dimension=fold_dimension(d),strict_angular=len(kept),rings=kept))
    all_four=[r for r in read('parquet-z-4444-belts.json')['belts'] if allowed(r['sectors'])]
    layers={(r['belt'],r['orbit']):r for r in read('parquet-z-4444-global-rim.json.gz')['layers']}
    def retain(archive):
        return [dict(r,edge_words=v['edge_words'],corner_words=v['corner_words']) for r in read(archive)['residual']
                if r['belt']!=327 and allowed_layer(v:=layers[r['belt'],r['orbit']])]
    universal=retain('parquet-z-4444-continuous-pending.json.gz')
    all_z4=retain('parquet-z-4444-neighbor-support-cover-128-unaccounted.json.gz')
    # Restriction to every Z marking quadrivalent licenses eliminating a
    # local marking if any seen Z lacks another still-active whole collar.
    # This test also preserves the one-sided mutual interval-bin constraints.
    store=read('parquet-z-4444-neighbor-universal-alignments.json.gz')
    rows=store['ids'];by={tuple(v):i for i,v in enumerate(rows)}
    masks={by[d['belt'],d['orbit']]:sum(1<<k for k in d['bins']) for d in all_z4}
    cv=Cover(128);waves=[]
    while True:
        newer={}
        for i,m in masks.items():
            b=rows[i][0]
            for h,opts in store['alignment'][i]:
                matches=defaultdict(int)
                for j,back in opts:
                    if j in masks:matches[rows[j][0],tuple(back)]|=masks[j]
                hit=0
                for (other,back),mm in matches.items():
                    hit|=cv.pull(b,tuple(h),other,back,mm)
                m&=hit
                if not m:break
            if m:newer[i]=m
        if masks==newer:break
        masks=newer;waves.append((len(masks),sum(z.bit_count() for z in masks.values())))
    surviving=[dict(r,bins=list(bits(m))) for r in all_z4 if (m:=masks.get(by[r['belt'],r['orbit']]))]
    isolated=[r for r in all_four if r['status']=='isolated']
    d=dict(seed=FACE,words=WORDS,five_link_patterns=pats,all_four_angular=all_four,
           isolated_four_link_fold_values=sum(len(r['leg_cosines']) for r in isolated),
           universal_layers=universal,all_quadrivalent_before_support=all_z4,
           all_quadrivalent_after_support=surviving,support_waves=waves)
    save(OUT/'parquet-c5-z-roots.json.gz',d)
    print('five-link patterns',[(p['degrees'],p['dimension'],p['strict_angular']) for p in pats])
    print('four isolated rings, folds',len(isolated),d['isolated_four_link_fold_values'])
    for label,rr in [('universal',universal),('all_four',all_z4),('support',surviving)]:
        print(label,len(rr),len({v['belt'] for v in rr}),sum([5]*5 in v['edge_words']+v['corner_words'] for v in rr))
    print('waves',waves)
if __name__=='__main__':
    with ctx.workprec(160):run()
