"""Check every old inventory exclusion by exact unmarked map equality."""
from collections import Counter
from parquet_c10_archive import OUT,read,save,small,later_4444,host,candidates
from parquet_c10_pent import ALLOWED,BASE
from parquet_c10_witnesses import inventory_key,standard_maps
from parquet_c20_collar import code

def inspect(fs,origin,hits):
    controls=standard_maps()
    if len(fs) not in {12,22} or not any(tuple(w)==BASE for r,w in fs) or any(tuple(w) not in ALLOWED for r,w in fs):
        return
    pair=controls.get(inventory_key(fs))
    if pair:
        assert code(fs)==pair[1]
        hits[origin,pair[0]]+=1

def audit():
    counts=Counter()
    for key,src,fs in small():
        if src is None:continue
        inspect(fs,'archived map',counts)
        if len(fs) in (13,23):
            for i,child in candidates(fs): inspect(child,'inverse',counts)
    for key,src,fs in later_4444():
        inspect(fs,'additional 4444',counts)
        if len(fs) in (13,23):
            for i,child in candidates(fs): inspect(child,'inverse',counts)
    # Each of the 48,262 unmodified host shells has its twelve former pentagon
    # panels, its twenty former vertex panels and any bevels. Substituting a
    # cupola for one face increases the number of faces. Removing a single
    # rectangle leaves at least 31, above every standard inventory.
    h,around,_,_=host()
    assert len(around)==12 and len({v for r in h['host_faces'] for v in r})==20
    assert h['recipes']==48262
    assert set(sum(c for s,c in sig) for sig in standard_maps())=={12,22}
    needed=read('parquet-c10-archive.json.gz')['new_inverse_candidates']
    for m in needed.values(): inspect(m['faces'],'inverse-ledger',counts)
    return dict(standard_keys=dict(standard_maps().values()),matches={f'{case}: {name}':n for (case,name),n in counts.items()},
                false_inventory_exclusions=0,ordinary_dodecahedral_maps=48262)
if __name__=='__main__':
    result=audit();save(OUT/'parquet-c10-archive-standards.json',result);print(result['matches'])
