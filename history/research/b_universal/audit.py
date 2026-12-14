"""Post hoc overlap and counts. Never imported by the independent programs."""
from collections import Counter,defaultdict
from multiprocessing import get_context
import json
from census import load_maps,OUT,CoreTopology,summary
from from_z import base
from length_test import phase,matrix,feasible
from wheels import controls,fingerprint

def positive(b):
    t=CoreTopology(b)
    cols,slots=matrix(t)
    return feasible(cols,set(range(len(cols)-len(slots))),set(slots.values()))

def branch(b):
    t=CoreTopology(b)
    if max(t.label)>6:return 'C'+str(max(t.label))
    plain=all(len(f)<=4 or t.label[f[0]]==5 for f in t.faces)
    return ('five words' if plain else 'B or H')+(' positive' if positive(b) else ' no metric')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    phase.install()
    z=load_maps(OUT/'from-z/certified.json.gz')
    full=set(controls())
    assert z<=full==load_maps(OUT/'survivors.json.gz')
    large=json.loads((OUT/'c20.json').read_text())['cores']
    assert {tuple(map(tuple,c['darts'])) for c in large}=={c for c in full if max(r[0] for r in c)>=12}
    assert {c for c in full if max(r[0] for r in c)<=6}==load_maps(OUT/'small/certified.json.gz')
    w=json.loads((OUT.parent/'parquet-pass-b-union/ordinary-core-union.json').read_bytes())['fibers']
    assert all(w[c['id']]['types']==c['count'] for c in large)
    assert len(set(map(fingerprint,full)))==len(full)==len(w)
    bases=load_maps(OUT/'bases.json.gz')
    kind={b:branch(b) for b in bases}
    assert {b for b in bases if kind[b]=='five words positive'}==load_maps(OUT/'from-z/contributing-bases.json.gz')
    totals=defaultdict(Counter)
    for k in kind.values():totals[k]['bases']+=1
    xs=sorted(full)
    with get_context('fork').Pool(5) as pool:
        for c,b in zip(xs,pool.imap(base,xs,chunksize=20)):
            k=kind[b]
            assert (c in z)==(k=='five words positive')
            totals[k].update(cores=1,old_type_count=w[fingerprint(c)]['types'])
    summary(OUT/'audit.json',dict(scope='comparison only. PP counts are old opening multiplicities',rows=totals))
