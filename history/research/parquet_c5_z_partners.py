"""Reroot a visible pentagon in a Z ring using full shared vertex stars."""
from collections import Counter
from itertools import chain
from parquet_c5_quad import OUT,load,save,SEED
from parquet_z_trivalent_totals import read
from parquet_z_trivalent import FACE
from parquet_c10_witnesses import physical_fans
from parquet_trivalent_survey import move_pattern

def stars_at_pentagons(r):
    n=len(r)
    def star(i,j):
        f=(FACE[i],*r[i]);k=j+1
        assert f[k]==5
        return f[k+1:]+f[:k]
    for i,s in enumerate(r):
        for j,f in enumerate(s[1:-1],1):
            if f==5:yield (star(i,j),)
        if s[-1]==5:
            k=(i+1)%n
            assert r[k][0]==5
            # The oriented adjacent pentagon traverses this Z edge backwards.
            yield (star(k,0),star(i,len(s)-1))

def index(rings):
    one=set();two=set()
    for q in rings:
        r=tuple(map(tuple,q))
        for d in (1,-1):
            for i in range(5):
                z=move_pattern(r,i,d);one.add(z[:1]);two.add(z[:2])
    return one|two

def sources(conservative=True):
    t=read('parquet-c5-anchored-belts.json')['belts']
    f=load(OUT/'parquet-c5-anchored-five.json.gz')['groups']
    q=[x['ring'] for x in load(OUT/'parquet-c5-quad.json.gz')['rows'] if x.get('layers')]
    v=[x['ring'] for x in load(OUT/'parquet-c5-five-verdicts.json.gz')['belts'] if not x['status'].startswith('excluded')]
    return [*t,*f['strict_fixed'],*f['strict_free'],*q,*v]

def run():
    d=load(OUT/'parquet-c5-z-roots.json.gz');idx=index(sources())
    rows=[]
    for p in d['five_link_patterns']:
        rings=p['rings']
        hits=[r for r in rings if all(s in idx for s in stars_at_pentagons(tuple(map(tuple,r))))]
        rows.append(dict(degrees=p['degrees'],dimension=p['dimension'],before=len(rings),after=len(hits),rings=hits))
    print('pentagon partners',[(p['degrees'],p['before'],p['after']) for p in rows])
    models=load(OUT/'parquet-c5-witnesses.json.gz')['models']
    controls=Counter()
    for key,m in models.items():
        fs=m['faces']
        own=index(r for i,r in physical_fans(fs,SEED))
        for _,z in physical_fans(fs,FACE):
            assert all(s in own for s in stars_at_pentagons(z))
            controls['Z_marks']+=1
        controls['models']+=1
    save(OUT/'parquet-c5-z-visible-pentagon.json.gz',dict(mode='any angular C5 surviving supplied first-layer tests',controls=controls,rows=rows))
    print(controls)


def open_only():
    from functools import cache
    from collections import defaultdict
    from parquet_z_3443_layers import glued_patch
    from parquet_z_4444_reroot_pilot import DUMMY_SPOKES,exterior
    from parquet_z_4444_neighbor_support_cover import Cover,bits
    from flint import ctx
    pent=read('parquet-pass-5.json')['belts']
    remaining=[tuple(map(tuple,d['fans'])) for d in pent.values() if 'open' in d['closure_status']]
    idx=index(remaining)
    rotated=sorted({move_pattern(r,i,s) for r in remaining for i in range(5) for s in (1,-1)})
    @cache
    def options(j,p,q,closed):
        m=0
        for i,rr in enumerate(rotated):
            f=rr[j]
            if len(p)+len(q)>len(f) or (closed and len(p)+len(q)!=len(f)):continue
            if f[:len(p)]!=p or (q and f[-len(q):]!=q):continue
            m|=1<<i
        return m
    def full_ok(row):
        faces,_=glued_patch(tuple(map(tuple,row['edge_words'])),tuple(map(tuple,row['corner_words'])),DUMMY_SPOKES)
        following,preceding=defaultdict(dict),defaultdict(dict)
        for f in faces:
            for j,v in enumerate(f.ring):
                p,q=f.ring[j-1],f.ring[(j+1)%len(f.ring)]
                following[v][p]=q,f.word[j];preceding[v][q]=p,f.word[j]
        anchors=[f for f in faces if tuple(f.word)==SEED]
        for f in anchors:
            valid=-1
            for j,v in enumerate(f.ring):
                valid&=options(j,*exterior(v,f.ring[j-1],f.ring[(j+1)%len(f.ring)],following,preceding))
            if not valid:return False
        return True
    d=load(OUT/'parquet-c5-z-roots.json.gz')
    inputs=[(q,[r for r in q['rings'] if all(s in idx for s in stars_at_pentagons(tuple(map(tuple,r))))]) for q in d['five_link_patterns']]
    five=[dict(degrees=q['degrees'],dimension=q['dimension'],rings=rs) for q,rs in inputs]
    orig=d['all_quadrivalent_after_support'];kept=[r for r in orig if full_ok(r)]
    store=read('parquet-z-4444-neighbor-universal-alignments.json.gz');ids=store['ids']
    pick={tuple(v):i for i,v in enumerate(ids)}
    masks={pick[v['belt'],v['orbit']]:sum(1<<k for k in v['bins']) for v in kept}
    cv=Cover(128);waves=[]
    while True:
        fresh={}
        for i,m in masks.items():
            b=ids[i][0]
            for h,opts in store['alignment'][i]:
                hit=0
                for j,rev in opts:
                    if j in masks:
                        hit|=cv.pull(b,tuple(h),ids[j][0],tuple(rev),masks[j])
                m&=hit
                if not m:break
            if m:fresh[i]=m
        if fresh==masks:break
        masks=fresh;waves.append((len(masks),sum(z.bit_count() for z in masks.values())))
    final=[dict(v,bins=list(bits(m))) for v in kept if (m:=masks.get(pick[v['belt'],v['orbit']]))]
    print('open P rings',len(remaining),'five-Z:',[(v['dimension'],len(v['rings'])) for v in five])
    print('four-Z',len(kept),len(final),len({r['belt'] for r in final}),sum([5]*5 in r['edge_words']+r['corner_words'] for r in final),waves)
    save(OUT/'parquet-c5-z-open-partners.json.gz',dict(open_pentagon_rings=len(remaining),five_link_patterns=five,
                     all_four_full_patch=len(kept),all_four_after_support=final,support_waves=waves))


if __name__=='__main__':
    from flint import ctx
    with ctx.workprec(160):
        run()
        open_only()
