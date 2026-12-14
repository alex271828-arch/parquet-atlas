"""Check coverage of every D5^3 residual window and deduplicate all closed marks."""
from fractions import Fraction
from collections import Counter
from parquet_c6_archive import BASE,canonical,physical_fans
from parquet_c20_collar import code
from parquet_c10_dimer_cycle import verify_partition
from parquet_z_3344_paired_anchors import load, save
from parquet_z_trivalent_totals import OUT


def run():
    def read(name):
        return load(OUT/f'parquet-c6-{name}.json.gz')
    ar=read('archive')
    ring=canonical(tuple(map(tuple,read('quad-angular')['rings'][127]['ring'])))
    archive_keys={k for k,v in ar['models'].items() if
                  any(tuple(map(tuple,r))==ring for j,r in v['marks'])}
    assert len(archive_keys)==19
    n=2**20
    full=read(f'pentagon-stations-{n}')
    free={i for i,rs in full['kept'] if rs}
    verify_partition(full['excluded']+[(i,n) for i in free])
    pin=read('pentagon-archive-pin')
    flank=read('pentagon-flanks-101806-101872')
    upper=read(f'pentagon-upper-{2**26}')
    assert not flank['retained']
    mid={i for i in free if flank['first']<=i<=flank['last']}
    def descendants(cells,d,expected,ceiling):
        assert all(ceiling%v==0 and d<=v<=ceiling and j*d//v in expected for j,v in cells)
        assert sum(Fraction(1,v) for _,v in cells)==Fraction(len(expected),d)
        sp=sorted((j*(ceiling//v),(j+1)*(ceiling//v)) for j,v in cells)
        assert all(p[1]<=q[0] for p,q in zip(sp,sp[1:]))
    descendants(flank['excluded'],n,mid,flank['maximum'])
    descendants(upper['excluded']+[(j,upper['maximum']) for j in upper['kept']],
                n,set(upper['parent_cells']),upper['maximum'])
    assert free==set(pin['boxes'])|mid|set(upper['parent_cells'])
    verdicts=['dimer-pin-5-3','dimer-pin-5-4','dimer-pin-5-5','dimer-pin-5-6',
              'dimer-pin-pentagon','dimer-pin-pentagon-flank','exceptional-wedges-128']
    all_ids=set(archive_keys);new=set()
    for name in verdicts:
        data=read(name)
        assert all(not r['deferred'] for r in data.get('rows',[]))
        assert not data.get('free')
        for k,m in data['models'].items():
            if m['status']=='realized':
                fs=m['faces'];assert code(fs)==k
                assert any(canonical(r)==ring for i,r in physical_fans(fs,BASE))
                all_ids.add(k)
                if k not in archive_keys:new.add(k)
    assert len(all_ids)==20 and len(new)==1
    typ=next(iter(new))
    fs=read('dimer-pin-pentagon')['models'][typ]['faces']
    profile=Counter('Z' if len(set(w))>1 else f'C{len(w)}' for _,w in fs)
    return dict(belt=128,closed=len(all_ids),rerooted=len(archive_keys),
                new=typ,new_profile=profile,types=sorted(all_ids))


if __name__=='__main__':
    data=run()
    save(OUT/'parquet-c6-pentagon-reconciled.json.gz',data)
    print(data['closed'],data['new_profile'])
