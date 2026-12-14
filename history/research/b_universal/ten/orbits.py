"""Certify paired decagon bases and count their independent bevels."""
from assemble import load_maps,OUT,CoreTopology,featured,bevels,pair,star,phase,reducing
from links import solve
from count import full
from length_test import feasible
from flint import ctx
from openings import cycles,dart_actions
from functools import lru_cache
from collections import Counter
from wheels import fingerprint
import json
def possible(t,at):
    # A face retains exactly one 3. Is it at a decagon pair
    # (T22) or at a fixed 454 corner (Q25)?
    other=star(t)
    events=[[],[]]
    for f in t.faces:
        if t.label[f[0]] not in (3,6):continue
        acute=[d for d in f if t.label[d]==3]
        if not acute:continue
        free=tuple(at[t.vid[d]] for d in acute if t.vid[d] in at)
        fixed=[d for d in acute if t.vid[d] not in at]
        if len(fixed)>1:continue
        assert all(other[d]==(10,10) for d in acute if t.vid[d] in at)
        assert all(other[d]==(4,5,4) for d in fixed)
        events[len(fixed)].append((free,len(acute)-1))
    return events

def fixed_count(g,events):
    bit,n=cycles(g)
    forbidden=[[]for _ in range(n)]
    live=[0]*(n+1)
    for S,k in events:
        if k>len(S):continue
        if not S:return 1<<n
        fs=tuple(bit[d] for d in S)
        last=max(fs).bit_length()-1
        forbidden[last].append((fs,k))
        for i in range(last+1):
            for v in fs:live[i]|=v
    @lru_cache(None)
    def count(i,m):
        if i==n:return 1
        return sum(count(i+1,mask&live[i+1]) for mask in (m,m|(1<<i))
                   if all(sum(bool(mask&v) for v in fs)!=k for fs,k in forbidden[i]))
    ans=(1<<n)-count(0,0)
    count.cache_clear()
    return ans

def certify(c):
    t=CoreTopology(c)
    assert featured(t) and not reducing(c)
    sites=bevels.sites(c)
    assert sites and all(t.label[d]==10 for d in sites)
    assert all(d in sites for d,e in enumerate(t.twin) if d<e and t.label[d]==t.label[e]==10)
    assert not any(len(f)==5 and t.label[f[0]]!=5 for f in t.faces)
    folds,pending=solve(t)
    assert not pending and len(folds)==len(c)
    cols,slots=full(t)
    assert not slots and feasible(cols,set(range(len(cols))),set())
    ends={v:d for d in sites for v in (t.vid[d],t.vid[t.twin[d]])}
    assert len(ends)==2*len(sites)
    T,Q=possible(t,ends)
    ans=[]
    for m in dart_actions(t):
        g={d:ends[t.vid[m[d]]] for d in sites}
        assert set(g.values())==set(sites)
        assert all(g[d]==ends[t.vid[m[t.twin[d]]]] for d in sites)
        ans.append(tuple(fixed_count(g,ev) for ev in (T,Q,T+Q)))
    sums=[sum(a) for a in zip(*ans)]
    n=len(ans)
    assert all(a%n==0 for a in sums)
    tcount,qcount,total=[a//n for a in sums]
    assert total>0
    return dict(fixed=sorted(ans),sites=len(sites),group=n,types=total,
                T22_only=total-qcount,Q25_only=total-tcount,both=tcount+qcount-total)

def main():
    phase.install()
    paired=load_maps(OUT/'paired.json.gz')
    assert paired=={c for c in load_maps(OUT/'angular.json.gz') if pair(CoreTopology(c))}
    with ctx.workprec(192):
        rows={fingerprint(c):certify(c) for c in sorted(paired)}
    assert len(rows)==len(paired)
    totals={key:sum(r[key] for r in rows.values()) for key in ('types','T22_only','Q25_only','both')}
    print(len(rows),totals)
    (OUT/'bevels.json').write_text(json.dumps(rows,sort_keys=True,indent=1)+'\n')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    main()
