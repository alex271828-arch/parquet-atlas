"""Reconcile all 244 reduced-budget angular rows with closed maps and frontiers."""
from collections import Counter
from flint import ctx
from parquet_hp_outer import ball,spokes
from parquet_smallz_four_growth import consistent,menu
from parquet_smallz_four_polar import Polar
from parquet_z_3344_paired_anchors import load,save
from parquet_z_4433_controls import markings
from parquet_z_4444_isolated_rim import rim_types
from parquet_z_4444_marks_fixed import seed_hinges
from parquet_z_4444_reroot_pilot import new_models
from parquet_z_trivalent import FACE
from parquet_z_trivalent_totals import OUT,read
from parquet_c5_quad import WORDS,ADJACENT,LABELS
from parquet_z_4444_continuous_cover import rim_pass,obligations


def controls():
    models=new_models()
    for k,rec in read('parquet-z-4444-continuous-summary.json')['models'].items():
        models[k]=read(rec['record'])['realized'][k]
    counts=Counter();ring_count=Counter()
    for k,m in models.items():
        if not all(tuple(w) in WORDS for vs,w in m['faces']):continue
        for j,(r,p,c) in markings(m['faces'],(4,)*4):
            # Only continuous belts have both leg folds equal. seed_hinges
            # is independent of the reflection used on these symmetric rings.
            if r!=tuple((x[::-1]) for x in (r[1],r[0],r[3],r[2])):continue
            es=list(map(ball,seed_hinges(m,j)))
            hs=tuple(h for i,(f,fan) in enumerate(zip(FACE,r)) for h in spokes(f,fan,es[i-1],es[i]))
            rim=rim_types(p,c)
            assert rim_pass(rim,obligations(hs,words=WORDS,allowed=LABELS,adjacent=ADJACENT),True)
            polar=Polar(r,es,p,c)
            assert consistent(rim,lambda v:menu(v,hs),polar.support)!='inconsistent',(k,j)
            counts[k]+=1
            ring_count[r]+=1
    return dict(models=len(counts),marks=sum(counts.values()),rings=len(ring_count))


def main():
    src=load(OUT/'parquet-c5-z-roots.json.gz')
    index=load(OUT/'parquet-small-z-models.json.gz')['by_belt']
    lookup={tuple(map(tuple,r['ring'])):set(r['types']) for r in index}
    from parquet_z_trivalent import reflect
    from parquet_small_z_shared_stars import ID
    discovered=load(OUT/'parquet-smallz-4444-walked-models.json.gz')['models']
    for key,model in discovered.items():
        for _,(r,_,_) in markings(model['faces'],(4,)*4):
            lookup.setdefault(min(r,reflect(r)),set()).add(key)
    grown=load(OUT/'parquet-smallz-4444-growth-1024.json.gz')['belts']
    frontier=load(OUT/'parquet-small-z-open-boundaries.json.gz')['frontier']
    open_rows={}
    for g in grown:
        active=frontier.get('4444.'+str(g['belt']),{})
        open_rows[g['belt']]=[l for l in g['layers'] if l['bins'] and
            ''.join(str(ID[tuple(w)]) for w in l['edge_words']+l['corner_words']) in active]
    out={}
    for b in src['all_four_angular']:
        n=b['belt']; live=open_rows.get(n,[])
        r=tuple(map(tuple,b['sectors']))
        out[n]=dict(ring=r,fold_branch=b['status'],known_types=sorted(lookup.get(r,())),
                    status='open' if live else 'exhausted',open_layers=[v['orbit'] for v in live])
    unique=set().union(*(set(v['known_types']) for v in out.values()))
    with ctx.workprec(192):
        checked=controls()
    summary=dict(angular=len(out),exhausted=sum(r['status']=='exhausted' for r in out.values()),
                 with_witness=sum(bool(r['known_types']) for r in out.values()),witness_types=len(unique),
                 open=sum(r['status']=='open' for r in out.values()),physical_controls=checked)
    print(summary)
    save(OUT/'parquet-smallz-4444-ledger.json.gz',dict(summary=summary,belts=out))

if __name__=='__main__':main()
