"""The angular base in the last section, numbered by the least dart in each star."""
from census import OUT,load_maps,CoreTopology,unsaturate,phase,wheels
from from_z import base
from length_test import matrix,feasible
from certify_small import check_metric,fans_of
import gzip,json

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    phase.install()
    b,=[c for c in load_maps(OUT/'bases.json.gz') if wheels.fingerprint(c).startswith('259b40a6')]
    t=CoreTopology(b)
    x={s[0]:j for j,s in enumerate(t.stars)}
    for f in t.faces:
        print([x[t.vid[d]] for d in f],''.join(str(t.label[d]) for d in f))
    cols,sites=matrix(t)
    assert not sites and not feasible(cols,set(range(len(cols))),set())
    pairs=[]
    for j in (8,9):
        s=t.stars[j]
        assert tuple(t.label[d] for d in s) in ((3,4,3,4),(4,3,4,3))
        pairs.append(tuple(d for d in s if t.label[d]==3))
    child=unsaturate(b,pairs)
    assert base(child)==b
    target=CoreTopology(child)
    assert not target.optional
    with gzip.open(OUT/'small/proofs.jsonl.gz','rt') as f:
        proof,=[row[2] for row in map(json.loads,f) if row[0]==wheels.fingerprint(child)]
    assert check_metric(target,proof,*fans_of(target))
    print('Strict B core',wheels.fingerprint(child))
