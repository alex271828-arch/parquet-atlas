"""Exact Q(sqrt(5)) intrinsic decagon equations and certified 3535 openings."""
import json
from assemble import OUT,CoreTopology,load_maps,star
from links import solve
from census import phase
from wheels import fingerprint
from length_test import matrix
from openings import opening_count
def full(t):
    assert set(t.label)<={3,4,5,6,10}
    cols,slots=matrix(t)
    if not t.pentagons:
        cols=[[[j for k in g[0]for j in (k,0)], [j for k in g[0]for j in (0,k)]]for g in cols]
    old={d:i for i,d in enumerate(d for d,g in enumerate(t.twin) if d<g)}
    # First two direction vectors form the coordinate basis. The
    # recurrence u_{i+2}=(1+tau) u_{i+1}-u_i uses tau^2=1-tau.
    for f in t.faces:
        if len(f)!=10:continue
        for j in (0,1):
            i=len(cols[0][0])
            for g in cols:
                for col in g:col.extend([0,0])
            a,b,p,q=1-j,0,j,0
            for d in f:
                x,y=cols[old[min(d,t.twin[d])]]
                x[i],x[i+1],y[i],y[i+1]=a,b,b,a-b
                a,b,p,q=p,q,p+q-a,p-b
            assert (a,b,p,q)==(1-j,0,j,0)
    return cols,slots
def count():
    phase.install()
    counts={}
    for i,c in enumerate(sorted(load_maps(OUT/'survivors.json.gz'))):
        t=CoreTopology(c)
        a,p=solve(t)
        assert not p and len(a)==len(c)
        st=star(t)
        for f in t.faces:
            if sorted(t.label[d] for d in f)==[3,6,6,6,6]:
                assert not all(st[d] in ((10,10),(4,5,4)) if t.label[d]==3 else sorted(st[d])==[4,10] for d in f)
        assert fingerprint(c) not in counts
        counts[fingerprint(c)]=opening_count(t,*full(t),frozenset(t.optional))
        if i%100==0:print(i,flush=True)
    print('cores',len(counts),'openings',sum(v['types']for v in counts.values()),flush=True)
    (OUT/'openings.json').write_text(json.dumps(counts,sort_keys=True,indent=1)+'\n')
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run with assertions enabled")
    count()
