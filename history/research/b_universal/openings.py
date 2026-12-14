"""Count B openings by disjoint Boolean cubes. Use no archived multiplicities."""
import argparse,json,gzip
from functools import lru_cache
from multiprocessing import get_context
from pathlib import Path
from time import monotonic
from census import CoreTopology,marks,phase,load_maps,OUT
from length_test import matrix
from certify_small import links,fans_of
from wheels import fingerprint
from flint import fmpz_mat

def cycles(g):
    ids={}
    k=0
    for v in g:
        if v in ids:continue
        w=v
        while w not in ids:
            ids[w]=1<<k
            w=g[w]
        assert w==v
        k+=1
    return ids,k

def count(cubes,events,permutation):
    bit,n=cycles(permutation)
    def mask(S):
        return sum({bit[v] for v in S})
    @lru_cache(None)
    def union(terms,free):
        if not terms:return 0
        if (0,0) in terms:return 1<<free
        a,b=min(terms,key=lambda ab:(ab[0]|ab[1]).bit_count())
        x=(a|b)&-(a|b)
        return (union(frozenset((i&~x,j) for i,j in terms if not j&x),free-1)+
                union(frozenset((i,j&~x) for i,j in terms if not i&x),free-1))
    pos=[(mask(i),mask(j)) for i,j in events]
    total=0
    for opened,closed in cubes:
        p,q=mask(opened),mask(closed)
        if p&q:continue
        terms=frozenset((i&~p,j&~q) for i,j in pos if not (p|i)&(q|j))
        total+=union(terms,n-(p|q).bit_count())
    union.cache_clear()
    return total

def partition(cols,slots,blocked):
    """If the required columns cannot balance, a negative dual
    column has to enter. Otherwise split only outside their span.
    """
    permanent=[c for group in cols[:len(cols)-len(slots)] for c in group]
    upper=frozenset(slots)-blocked
    if len(upper)>=3:
        # Find the maximal self-balancing subset of old columns.
        # Project off its span, since any signed increment there is
        # harmless after rescaling its strictly positive balance.
        Q=permanent
        rest=[]
        while Q:
            live,proof=phase.lengths._phase_one(Q)
            assert phase.lengths._verified(Q,live,proof)
            if live:break
            reduced=[]
            for c in Q:
                (rest if sum(a*b for a,b in zip(c,proof)) else reduced).append(c)
            assert len(reduced)<len(Q)
            Q=reduced
        if Q:
            A=fmpz_mat(Q)
            kernel,k=A.nullspace()
            assert A.rank()+k==A.ncols() and (A*kernel).is_zero() and kernel.rank()==k
            def project(group):
                return [[int(row[j]) for j in range(k)] for row in (fmpz_mat(group)*kernel).tolist()] if group else []
            cols=[None]*(len(cols)-len(slots))+[project(g) for g in cols[-len(slots):]]
            permanent=project(rest)
    def step(yes,no,free):
        C=permanent+[c for v in sorted(yes) for c in cols[slots[v]]]
        live,proof=phase.lengths._phase_one(C)
        assert phase.lengths._verified(C,live,proof)
        if not live:
            def negative(v):
                return any(sum(i*j for i,j in zip(c,proof))<0 for c in cols[slots[v]])
            needs=sorted(v for v in free if negative(v))
            for v in needs:
                free=free-{v}
                yield from step(yes|{v},no,free)
                no=no|{v}
            return
        if free:
            more=[(v,c) for v in sorted(free) for c in cols[slots[v]]]
            M=fmpz_mat(C+[c for v,c in more]).transpose()
            E,den,r=M.rref()
            if r and not any(E[r-1,j] for j in range(len(C))):
                v=next(v for j,(v,_) in enumerate(more,len(C)) if E[r-1,j])
                yield from step(yes|{v},no,free-{v})
                yield from step(yes,no|{v},free-{v})
                return
        yield yes,no
    return list(step(frozenset(),blocked,upper))

def allowed(t,cert):
    fans,n=fans_of(t)
    assert not links.verify(fans,n,cert)
    if not t.optional:return frozenset()
    h=links.P(cert['polynomial'])
    a,b=(links.Q(int(x),10**70) for x in cert['interval'])
    c,*y=[links.P(v[:-1])/links.Q(v[-1]) for v in cert['values']]
    assert len(y)==n
    blocked=set()
    for s,(_,rays) in zip(t.stars,fans,strict=True):
        if s[0] in t.optional:
            for e in rays:
                delta=(4*y[e]-2+c)%h
                if delta:
                    assert links.interval_sign(delta,a,b) in (-1,1)
                    blocked.add(s[0])
                    break
    return frozenset(t.optional)-blocked

def opening_count(t,cols,slots,eligible):
    blocked=frozenset(t.optional)-eligible
    cubes=partition(cols,slots,blocked)
    events=marks(t)
    fixed=[]
    for g in vertex_actions(t):
        assert {g[v] for v in blocked}==blocked
        fixed.append(count(cubes,events,g))
    m,r=divmod(sum(fixed),len(fixed))
    assert not r and m>0
    return dict(types=m,group=len(fixed),cubes=len(cubes),fixed=sorted(fixed),eligible=len(eligible))

def big_circulation(t,cols,slots,eligible):
    # The sole 30-site example. Verify the projected length subspace
    # directly, without assuming a regular realization in the input.
    import networkx as nx
    import parquet_sixty_q27_icosahedral_circulations as circ
    assert len(eligible)==len(slots)==30 and len(t.stars)==30
    assert sorted(map(len,t.faces))==[3]*20+[5]*12 and set(t.label)=={3,5}
    pentagons=[{t.vid[d] for d in f} for f in t.faces if len(f)==5]
    ends={v:tuple(i for i,p in enumerate(pentagons) if v in p) for v in slots}
    G=nx.Graph()
    for a,b in ends.values():G.add_edge(a,b)
    mapping=next(nx.isomorphism.GraphMatcher(G,nx.icosahedral_graph()).isomorphisms_iter())
    edges,faces,group,triangles,arcs,simplex=circ.incident_data()
    index={v:edges.index(tuple(sorted((mapping[a],mapping[b])))) for v,(a,b) in ends.items()}
    assert len(set(index.values()))==30
    assert sorted(sum(1<<index[t.vid[d]] for d in f) for f in t.faces if len(f)==3)==sorted(triangles)
    auto=[tuple(index[g[v]] for v in sorted(index,key=index.get)) for g in vertex_actions(t)]
    assert sorted(auto)==sorted(group)
    # Q(t) is represented by two columns per side. Projection leaves
    # two independent copies of incidence on the directed edges of K6.
    A=fmpz_mat([c for g in cols[:-30] for c in g])
    assert not any(map(sum,A.transpose().tolist()))
    N,k=A.nullspace()
    assert A.rank()+k==A.ncols() and (A*N).is_zero() and N.rank()==k
    order=sorted(index,key=index.get)
    E=fmpz_mat([c for v in order for c in cols[slots[v]]])*N
    H=fmpz_mat([[int(r==q)*((u==j)-(v==j)) for j in range(6) for q in (0,1)]
                for u,v in arcs for r in (0,1)])
    assert E.rank()==H.rank()==10
    assert fmpz_mat([a+b for a,b in zip(E.tolist(),H.tolist())]).rank()==10
    fixed=[]
    for size,cycles in circ.conjugacies(group):
        f=circ.fixed_for_class(cycles,triangles,arcs)[1]
        fixed.extend([f]*size)
    m,r=divmod(sum(fixed),len(group))
    assert r==0 and len(fixed)==len(group)
    return dict(group=len(fixed),fixed=sorted(fixed),eligible=30,types=m,cubes=0,method='circulations')


def task(pair):
    code,cert=pair
    t=CoreTopology(code)
    assert max(t.label)<=6
    now=monotonic()
    routine=big_circulation if len(t.optional)==30 else opening_count
    report=routine(t,*matrix(t),allowed(t,cert))
    if monotonic()-now>3:print('slow',fingerprint(code)[:8],len(t.optional),report['cubes'],report['types'],round(monotonic()-now,2),flush=True)
    return fingerprint(code),report

def inputs(folder):
    codes={fingerprint(c):c for c in load_maps(folder/'certified.json.gz')}
    with gzip.open(folder/'proofs.jsonl.gz','rt') as f:
        for line in f:
            digest,status,cert=json.loads(line)
            if status=='strict':
                yield codes.pop(digest),cert
    assert not codes

def run(a):
    phase.install()
    with get_context('fork').Pool(a.workers) as pool:
        for folder in a.inputs:
            start=monotonic()
            counts={}
            for i,(key,report) in enumerate(pool.imap_unordered(task,inputs(folder),chunksize=6),1):
                assert key not in counts
                counts[key]=report
                if i%500==0:print(i,round(monotonic()-start,2),flush=True)
            path=folder/'openings.json'
            path.write_text(json.dumps(counts,sort_keys=True,separators=(',',':'))+'\n')
            print(folder,len(counts),sum(r['types'] for r in counts.values()),
                  'types, max cubes',max(r['cubes'] for r in counts.values()),flush=True)


def dart_actions(t):
    """All oriented and reflected automorphisms of the labelled dart map."""
    opposite = t.twin
    rev = [t.follow[opposite[t.prev[d]]] for d in range(len(opposite))]
    for nxt, across in [(t.follow,opposite),(t.prev,rev)]:
        for root in range(len(opposite)):
            mapping = {0:root}
            queue = [0]
            for d in queue:
                j = mapping[d]
                if t.label[d]!=t.label[j]:
                    break
                compatible = True
                for a,b in ((t.follow[d],nxt[j]),(opposite[d],across[j])):
                    if a in mapping and mapping[a]!=b:
                        compatible = False
                        break
                    if a not in mapping:
                        mapping[a]=b
                        queue.append(a)
                if not compatible:
                    break
            else:
                assert len(set(mapping.values()))==len(opposite)
                yield mapping

def vertex_actions(t):
    for mapping in dart_actions(t):
        yield {v:t.vid[mapping[v]] for v in t.optional}


if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('inputs',nargs='+',type=Path)
    p.add_argument('--workers',default=5,type=int)
    run(p.parse_args())
