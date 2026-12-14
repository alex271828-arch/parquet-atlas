"""Reconcile Q27 with the trivalent and other single-quadrivalent B marks.

The exterior sectors at a vertex on a core face depend only on the opening
of that vertex. An expansion of a face is therefore read from at most five
bits regardless of how many other optional sites the core has. All metric and
normal-fan restrictions come from the sealed Q27 master.
"""
from collections import Counter,defaultdict
from functools import cache
from hashlib import sha256
import argparse
import json
from pathlib import Path

from parquet_sixty_43334_194_intrinsic import archive_records,constrain
from parquet_sixty_43334_194_prior import Diagram,subsets
from parquet_sixty_43334_folded_q27 import ARCHIVE,core_codes
from parquet_sixty_43443_controls import physical_b_layers
from parquet_sixty_43443_remaining_families import lift,orbit_counts,symmetries
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_q27_finite_union import move
from parquet_sixty_q27_two_core_audit import expand
from parquet_sixty_trivalent_sweep import DATA,atomic_json,fingerprint,worker_pool

OUT=DATA/'parquet-pass-b-union'
SINGLE=DATA/'parquet-sixty-single-quad/summary.json'
TRI=(3,3,3,3,3)
QUAD=(4,3,3,3,3)


@cache
def ring_ids():
    rows=json.loads(SINGLE.read_bytes())['patterns']['acute']['belts']
    return {tuple(map(tuple,row['corner_states'])):row['belt'] for row in rows}


def mirror(r):
    return tuple(s[::-1] for s in (r[0],*r[:0:-1]))


def kind(r):
    d=tuple(len(s)+1 for s in r)
    if d==TRI:
        return 0
    if d==QUAD:
        return ring_ids()[min(r,mirror(r))]
    return None


def local_marks(t,bits):
    stars={}
    for star in t.stars:
        for i,d in enumerate(star):
            # follow[twin[d]] walks via the outgoing edge. For our stored
            # sector reading the entering face must appear first.
            around=star[i+1:]+star[:i]
            stars[d]=tuple(t.label[j] for j in reversed(around))
    terms=defaultdict(set)
    for face in t.faces:
        w=[t.label[d] for d in face]
        if len(w)>5 or set(w)-{3,6}:continue
        slots=[bits.get(t.vid[d],0) for d in face]
        assert all(k==3 or not b for k,b in zip(w,slots))
        scope=sum(slots)
        for on in subsets(scope):
            if len(w)+on.bit_count()!=5:continue
            seq=[];ext=[]
            for d,b in zip(face,slots):
                if b&on:
                    seq.extend((6,6));ext.extend(((5,6),(6,5)))
                else:
                    seq.append(t.label[d]);ext.append(stars[d])
            if sorted(seq)!=[3,6,6,6,6]:continue
            j=seq.index(3)
            key=kind(tuple(ext[j:]+ext[:j]))
            if key is not None:terms[key].add((on,scope^on))
    return terms


def read_physical(t,bits,m):
    faces=expand(t,{v for v,p in bits.items() if p&m})
    return {key for mark in physical_b_layers(faces) if (key:=kind(mark.belt)) is not None}


def no(dd):
    @cache
    def complement(root):
        if root<2:return 1-root
        i,l,r=dd.nodes[root]
        return dd.node(i,complement(l),complement(r))
    return complement


def measure(job):
    uid,code,rec=job
    assert fingerprint(code)==uid
    t=CoreTopology(code)
    sites=sorted(t.optional)
    bits={v:1<<i for i,v in enumerate(sites)}
    assert rec['site_vertex_darts']==sites
    n=len(sites);full=(1<<n)-1
    terms=local_marks(t,bits)
    # A separate reading uses expanded physical dart maps in both orientations.
    probes={0,full,full&int(uid[:16],16)}
    if n<=4:probes=set(range(full+1))
    for probe in probes:
        fast={k for k,rows in terms.items() if any(probe&a==a and not probe&b for a,b in rows)}
        assert fast==read_physical(t,bits,probe),(uid,probe,fast,read_physical(t,bits,probe))
    canonical_triangles={sum(bits[t.vid[d]] for d in f) for f in t.seeds}
    qterms={(sub,mark^sub) for mark in canonical_triangles for sub in subsets(mark) if sub.bit_count()==2}
    assert terms[27]==qterms
    total=rec['union'] if 'union' in rec else rec['fixed']+rec['additional']
    row=dict(sites=n,types=total,facets=len(t.faces),physical_readback_masks=len(probes))
    if not total:
        row['incidence']={}
        return uid,row
    others=terms.keys()-{27}
    if not others:
        row['incidence']={'Q27':total}
        return uid,row

    assert 'positive_clauses' in rec,'unaligned exceptional parent'
    dd=Diagram(n);group=symmetries(t,sites)
    assert len(group)==(rec['automorphism_action_size'] if 'automorphism_action_size' in rec else len(rec['automorphism_fixed_counts']))
    modes={(move(allow,g),move(mark,g)) for *_,allow,mark in rec['occurrences'] for g in group}
    angular=lift(dd,{(a,(full^allow)|(mark^a)) for allow,mark in modes for a in subsets(mark) if a.bit_count()==2})
    separators=rec.get('separator_pairs')
    if separators is None:
        separators=[p for block in rec['relation_blocks'] for p in block['separators']]
    positive=constrain(dd,angular,dict(status='complete',site_vertex_darts=sites,positive_clauses=rec['positive_clauses'],separator_pairs=separators))
    complement=no(dd)
    # The residual finite single-quad belts are owned after Q9, Q25 and Q27.
    # Preserve their presence as a group for the independent finite cross-check.
    regions={'Q27':positive}
    for tag,keys in [('T',[0]),('Q9',[9]),('Q25',[25]),('small',sorted(others-{0,9,25}))]:
        indicator=lift(dd,{r for k in keys for r in terms.get(k,())})
        if not indicator:continue
        regions={label+(('+'+tag) if choice else ''):dd.apply(old,indicator if choice else complement(indicator),True)
                 for label,old in regions.items() for choice in (False,True)}
    counts=orbit_counts(dd,group,regions)
    assert sum(counts.values())==total,(uid,counts,total)
    row['incidence']=counts
    return uid,row


def main(jobs):
    master=ARCHIVE/'classification.json';raw=master.read_bytes()
    d=json.loads(raw);records=archive_records();codes=core_codes(d)
    assert set(records)==set(codes) and len(codes)==d['distinct_angular_cores']
    results={}
    with worker_pool(jobs) as pool:
        tasks=[(uid,code,records[uid][0]) for uid,code in sorted(codes.items())]
        for uid,row in pool.map(measure,tasks,chunksize=8):results[uid]=row
    areas=Counter();probes=0
    for r in results.values():
        areas.update(r['incidence']);probes+=r['physical_readback_masks']
    assert sum(areas.values())==d['distinct_closed_PP_types']
    agg=dict(raw_types=sum(areas.values()),
             with_trivalent=sum(x for k,x in areas.items() if '+T' in k),
             with_q9=sum(x for k,x in areas.items() if '+Q9' in k),
             with_q25=sum(x for k,x in areas.items() if '+Q25' in k),
             with_smaller_belts=sum(x for k,x in areas.items() if '+small' in k),
             outside_trivalent_q9_q25=sum(x for k,x in areas.items() if not set(k.split('+'))&{'T','Q9','Q25'}),
             outside_q9_q25=sum(x for k,x in areas.items() if not set(k.split('+'))&{'Q9','Q25'}))
    data=dict(scope='All realised Q27 masks, divided by the other physical B markings in each unmarked type, up to reflection.',
              inputs={'q27_classification_sha256':sha256(raw).hexdigest(),'acute_ring_table_sha256':sha256(SINGLE.read_bytes()).hexdigest()},
              core_record_digests_sha256=sha256(''.join(f'{u} {h}\n' for u,(_,_,h) in sorted(records.items())).encode()).hexdigest(),
              angular_cores=len(results),positive_cores=sum(r['types']>0 for r in results.values()),physical_readback_masks=probes,
              summary=agg,exact_memberships=areas,cores=results)
    atomic_json(OUT/'q27-marks.json',data)
    print(agg,areas,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--jobs',type=int,default=4)
    a=p.parse_args()
    if not __debug__ or a.jobs<1:p.error('Positive worker count and enabled proof assertions required')
    main(a.jobs)
