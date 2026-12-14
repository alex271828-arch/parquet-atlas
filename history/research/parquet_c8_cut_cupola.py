"""Excise and replace the cut square cupola on the free octagonal layer 43.1.

The removal has a planar C8 section. Check each physical rim in its original
orientation so that a uniquely admissible phase stays attached to its side.
"""
from collections import Counter
from functools import cache
from flint import ctx
from parquet_c8_anchored import hinges,decode_fold
from parquet_c8_archive import BASE, N, canonical, nonfamily, physical_fans, standard_examples
from parquet_c20_collar import code
from parquet_gj_angle_checks import angle,fold_cosine,c,s
from parquet_hp_window import quad_domain
from parquet_mixed_chains import REAL
from parquet_z_3344_paired_anchors import load,save
from parquet_z_trivalent_totals import OUT

Q=(3,3,3)
QUAD=(Q,)*N
RECT=(4,)*4
TRAP=(3,3,6,6)
WALLS=fold_cosine(N,3,4),fold_cosine(N,4,3)
ANCHOR=load(OUT/'parquet-c8-anchored-belts.json')['belts']
BELT={canonical(tuple(map(tuple,r))):i for i,r in enumerate(ANCHOR,1)}

@cache
def phases(r):
    if r==QUAD:
        lo,hi=quad_domain(N,Q)
        assert lo==-hi and all(REAL.gt(lo+w,0) for w in WALLS)
        return (0,1)
    if all(len(f)==3 for f in r):
        # The cap introduces sectors 60 + 90 in place of the old 135.
        assert any(180*sum(map(angle,f))>=210 for f in r)
        return ()
    folds=hinges(r)
    assert folds is not None
    return tuple(p for p in (0,1) if all(REAL.gt(decode_fold(x)+WALLS[(j-p)%2],0)
                                        for j,x in enumerate(folds)))

def checks():
    f,r=WALLS
    assert f==(1/REAL(3).sqrt()) and r==(1/REAL(2).sqrt())
    assert f/(1-f*f).sqrt()==-c(N)*r/(1-r*r).sqrt()
    assert r*s(N)==REAL(1)/2
    yes={i:phases(w) for w,i in BELT.items() if phases(w)}
    assert {i for i,p in yes.items() if len(p)==2}=={1,2,3,4,19,34,35,41,42}
    assert {i for i,p in yes.items() if len(p)==1}=={36}
    assert phases(QUAD)==(0,1)
    return yes

def cap(rim,p,fresh):
    crown=tuple(range(fresh,fresh+N))
    disk=[(crown,BASE)]
    for i,v in enumerate(rim):
        j=(i+1)%N
        disk.append(((v,rim[j],crown[j],crown[i]),TRAP if i%2==p else RECT))
    return disk

def parent_models(extra_paths=()):
    srcs=['archive','archive-cube','anchored-closures','triple-T','triple-Z',
          'dimer-square','dimer-square-opened',*extra_paths]
    parents={}
    def add(key,fs,source):
        assert key==code(fs)
        parents.setdefault(key,dict(faces=fs,sources=[]))['sources'].append(source)
    for source in srcs:
        data=load(OUT/f'parquet-c8-{source}.json.gz')
        for key,m in data['models'].items():
            if m.get('status','realized')=='realized':
                add(key,m['faces'],source)
        if source=='archive':
            for key,m in data['inverses'].items():
                add(key,m['faces'],'archive-inverse')
    for name,fs in standard_examples().items():
        add(code(fs),fs,name)
    return parents

def attachments(fs):
    fresh=1+max(v for f,_ in fs for v in f)
    for seat,r in physical_fans(fs,BASE):
        for p in phases(r):
            label='333^8' if r==QUAD else str(BELT[canonical(r)])
            child=fs[:seat]+fs[seat+1:]+cap(fs[seat][0],p,fresh)
            yield seat,p,label,child

def marked_free(fs,idx):
    w=next(r for i,r in physical_fans(fs,BASE) if i==idx)
    assert BELT[canonical(w)]==43
    # The alternating acute bases are opposite this crown. Verify the four
    # 120-degree wall sectors on the crown and four rectangular whole faces.
    rim=set(fs[idx][0]);sides=[]
    for j,(ring,word) in enumerate(fs):
        if j==idx or not rim.intersection(ring):continue
        assert len(rim.intersection(ring))==2
        pair=[a for a,v in zip(word,ring) if v in rim]
        if tuple(word)==RECT:sides.append('R')
        else:
            assert sorted(word)==[3,3,6,6] and pair==[6,6]
            sides.append('Z')
    assert Counter(sides)=={'R':4,'Z':4}

def run(extra_paths=()):
    angular=checks();parents=parent_models(extra_paths)
    models={};parent_rows={};incidence=Counter()
    for k,m in parents.items():
        fs=m['faces'];choices=[]
        for seat,p,label,child in attachments(fs):
            key=code(child);marked_free(child,len(fs)-1)
            assert nonfamily(child)
            row=dict(parent=k,seat=seat,phase=p,source_belt=label)
            if key not in models:
                models[key]=dict(faces=child,attachments=[])
            models[key]['attachments'].append(row)
            choices.append(dict(seat=seat,phase=p,source_belt=label,child=key))
            incidence[label]+=1
        if choices:parent_rows[k]=dict(sources=m['sources'],choices=choices)
    rim=tuple(range(8))
    fs=[(rim,BASE)]+cap(rim,0,8)
    k=code(fs)
    assert k not in models and nonfamily(fs)
    marked_free(fs,1)
    assert sorted(BELT[canonical(r)] for _,r in physical_fans(fs,BASE))==[19,43]
    models[k]=dict(faces=fs,attachments=[dict(parent='basal face',phase=0)])
    # An admissible seat elsewhere on a newly produced map must also be
    # represented. Test every physical attachment a second time.
    second=0
    for record in models.values():
        for _,_,_,child in attachments(record['faces']):
            assert code(child) in models
            second+=1
    return dict(anchored_phases=angular,all_333_phases=[0,1],tested_parents=len(parents),
                eligible_parents=len(parent_rows),physical_choices=sum(incidence.values()),
                incidence_by_belt=dict(incidence),distinct=len(models),isolated=k,
                second_sweep_choices=second,second_sweep_new=0,
                new_to_input_catalogue=len(set(models)-set(parents)),parents=parent_rows,models=models)

if __name__=='__main__':
    import sys
    with ctx.workprec(224):
        result=run(sys.argv[1:])
    save(OUT/'parquet-c8-cut-cupola.json.gz',result)
    print({k:v for k,v in result.items() if k not in ('parents','models')})
