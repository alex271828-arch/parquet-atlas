"""Verify coverage of the square-dimer folds and canonicalize the Q102 closures."""
from fractions import Fraction
from flint import ctx
from parquet_c6_archive import BASE,canonical,physical_fans
from parquet_c6_square_triangle_pin import run as check_triangle_pin
from parquet_c6_quad_rims import Station
from parquet_c10_dimer_cycle import verify_partition
from parquet_c20_collar import code
from parquet_mixed_chains import REAL
from parquet_sixty_q27_exact_read import read_exact
from parquet_z_3344_paired_anchors import load,save
from parquet_z_trivalent_totals import OUT


def run():
    def read(source):
        return load(OUT/f'parquet-c6-{source}.json.gz')

    def check_descendants(parents,children):
        span=lambda i,n:(Fraction(i,n),Fraction(i+1,n))
        parent_spans=[span(*p) for p in parents]
        children=sorted(span(*p) for p in children)
        assert all(a[1]<=b[0] for a,b in zip(children,children[1:]))
        assert all(any(a<=v and w<=b for a,b in parent_spans) for v,w in children)
        assert sum(b-a for a,b in children)==sum(b-a for a,b in parent_spans)

    row=read('quad-angular')['rings'][101]
    ring=canonical(tuple(map(tuple,row['ring'])))
    st=Station(row)
    archive=read('archive')
    already={k for k,r in archive['models'].items()
             if any(tuple(map(tuple,raw))==ring for _,raw in r['marks'])}
    ids=set(already)
    verdicts=[f'dimer-pin-4-{n}' for n in range(3,7)]
    verdicts+=['dimer-pin-square6','dimer-pin-square5','dimer-pin-square-flank','exceptional-wedges-102']
    result={}
    for name in verdicts:
        data=read(name)
        assert data['belt']==102 and not data.get('free')
        for r in data.get('rows',[]):
            assert not r['deferred']
        for r in data.get('layers',[]):
            for order in ('forward','reverse'):
                assert not r.get(order,{}).get('pending')
        valid={k for k,m in data['models'].items() if m['status']=='realized'}
        for k in valid:
            fs=data['models'][k]['faces']
            assert code(fs)==k and any(canonical(r)==ring for _,r in physical_fans(fs,BASE))
        ids.update(valid)
        result[name]=sorted(valid)
    assert result['dimer-pin-square6']==result['dimer-pin-4-3']
    assert result['dimer-pin-square5']==result['dimer-pin-4-5']

    mixed=read('square-stations-1048576')
    known=load(OUT/'parquet-c6-square-known-windows.json')
    n=mixed['maximum']
    open_cells={i:bracelets for i,bracelets in mixed['kept']}
    verify_partition(mixed['excluded']+mixed['deferred']+[(i,n) for i in open_cells])
    cap=read('square-pentagon-crown-524288')
    assert mixed['deferred']==cap['parent'] and not cap['kept']
    check_descendants(cap['parent'],cap['excluded'])
    assert all(rec['denominator']==n for rec in known)
    for rec,name in zip(known,['dimer-pin-square6','dimer-pin-square5'],strict=True):
        radicand=6 if name.endswith('6') else 5
        assert rec['root']==f'-sqrt({radicand})/3'
        assert read_exact(read(name)['fold'])==-REAL(radicand).sqrt()/3
    last=set(open_cells)-{i for d in known for i in d['cells']}
    assert last=={216163} and open_cells[216163]==['TTZ']
    x=read_exact(read('dimer-pin-square-flank')['fold'])
    cell=(x-st.lo)*n/(st.hi-st.lo)
    assert REAL.lt(216163,cell) and REAL.lt(cell,216164)
    ttt=check_triangle_pin()
    assert read_exact(ttt['unique_remaining_fold'])==read_exact(read('dimer-pin-square5')['fold'])

    ordinary=set(archive['archive_keys'])
    standards=set(archive['standards'])
    assert not standards&ids
    return dict(belt=102,closed=len(ids),outside_standard=len(ids-standards),
                witnessed_in_trapezoid_catalogue=len(ids&ordinary),
                archive_with_controls=len(already),additional_to_archive_with_controls=sorted(ids-already),
                fixed_fold_types=result,types=sorted(ids))


if __name__=='__main__':
    with ctx.workprec(192): d=run()
    save(OUT/'parquet-c6-square-reconciled.json.gz',d)
    print(d['closed'],d['witnessed_in_trapezoid_catalogue'],d['archive_with_controls'],
          len(d['additional_to_archive_with_controls']))
