"""Organize the finite single-quad atlas by maximal cores, sites and parent B faces."""
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
import json
from hashlib import sha256

from parquet_rim10_search_topology import map_code
from parquet_sixty_43443_controls import physical_b_layers
from parquet_sixty_q27_contract_maps import contract
from parquet_sixty_q27_core_geometry import CoreTopology
from parquet_sixty_q27_core_geometry_control import contract_witness,dart_alignment
from parquet_sixty_q27_two_core_audit import expand
from parquet_sixty_43443_remaining_families import symmetries
from parquet_sixty_q27_finite_union import move
from parquet_sixty_trivalent_sweep import DATA,atomic_json,fingerprint
from parquet_trivalent_survey import move_pattern
from parquet_pass_b_single_finite import run as finite


def word_name(w):
    s=tuple(w)
    return ''.join(map(str,min(o[j:]+o[:j] for o in (s,s[::-1]) for j in range(len(s)))))


def contact_components(t):
    pents=[j for j,f in enumerate(t.faces) if all(t.label[d]==5 for d in f)]
    links={j:set() for j in pents}
    for (_,u),(_,w) in t.optional.values():
        assert u in links and w in links and u!=w
        links[u].add(w);links[w].add(u)
    remaining=set(pents);result=[]
    while remaining:
        start=remaining.pop();todo=[start];nodes={start}
        while todo:
            new=links[todo.pop()] & remaining
            remaining-=new;todo.extend(new);nodes|=new
        result.append((len(nodes),sum(u in nodes and w in nodes for (_,u),(_,w) in t.optional.values())))
    return tuple(sorted(result,reverse=True))


def run():
    codes={};records=defaultdict(dict);sources=Counter();stats=Counter()
    def observe(uid,code,fs,marks,lookup):
        raw,t,phys=contract_witness(fs)
        can,count=contract(code)
        key=fingerprint(can)
        assert codes.setdefault(key,can)==can
        # Face order survives restriction, so identify the pre-opening face of each physical B.
        assert len(t.faces)==len(fs)
        distinct=tuple(sorted({word_name([t.label[d] for d in t.faces[m.seed]]) for m in marks}))
        assert set(distinct)<={'333','3366','3636','36666'}
        sources[distinct]+=1
        data=[]
        for m in marks:
            pattern=''.join(map(str,m.degrees));nm=word_name([t.label[d] for d in t.faces[m.seed]])
            belt=lookup[min(m.belt,move_pattern(m.belt,0,-1))] if pattern=='43333' else None
            data.append((pattern,belt or 0,nm))
        info=dict(opened=count,marks=sorted(data),distinct_degrees=len({q[0] for q in data}),distinct_single=len({q[1] for q in data if q[1]}))
        records[key][uid]=info
    finite(observe)
    classes=Counter();expanded=Counter();hist=Counter()
    scored=[]
    for key,items in records.items():
        t=CoreTopology(codes[key])
        spec=Counter(word_name([t.label[d] for d in f]) for f in t.faces)
        signature=(len(t.faces),len(t.optional),contact_components(t))
        classes[signature]+=1;expanded[signature]+=len(items);hist[len(items)]+=1
        n=len(t.optional)
        if 2<=n<=7 and len(items)>1:
            best=max(((z['distinct_single'],z['distinct_degrees'],len(set(q[2] for q in z['marks'])),len(z['marks']),u) for u,z in items.items()))
            scored.append((best[0]>1 and best[1]>1,best[0],best[1],best[2],-n,best[3],key))
    # Select the smallest complete Boolean fiber that also has multiple physical views.
    ranked=sorted(scored,reverse=True)
    chosen=None
    for row in ranked:
        key=row[-1];code=codes[key];items=records[key]
        t=CoreTopology(code);sites=sorted(t.optional)
        group=symmetries(t,sites);expanded_ids={}
        for mask in range(1<<len(sites)):
            if mask!=min(move(mask,p) for p in group):continue
            faces=expand(t,{v for j,v in enumerate(sites) if mask & (1<<j)})
            uid=fingerprint(map_code(faces,None))
            assert uid not in expanded_ids
            expanded_ids[uid]=mask
        if set(expanded_ids)==items.keys():
            chosen=key,t,items,sites,group,expanded_ids
            break
    assert chosen
    key,t,items,sites,group,ids=chosen
    example=dict(core_id=key,canonical_darts=codes[key],vertices=len(t.stars),edges=len(t.label)//2,
                 faces=len(t.faces),face_words=dict(Counter(word_name([t.label[d] for d in f]) for f in t.faces)),
                 sites=sites,site_group_actions=group,pentagon_contact_components=contact_components(t),
                 all_mask_orbits=[dict(map_id=uid,mask=m,opened=items[uid]['opened'],all_B_marks=items[uid]['marks'])
                                 for uid,m in sorted(ids.items(),key=lambda q:q[1])])
    owned={key:sum(all(d!='33333' and belt not in (9,25,27) for d,belt,_ in member['marks'])
                   for member in members.values()) for key,members in records.items()}
    assert sum(owned.values())==1083
    return dict(scope='All closed angle-labelled maps on the 24 residual single-quad belts other than Q9, Q25, Q27; frame and length existence established in single-finite.json.',
                physical_maps=sum(map(len,records.values())),underlying_cores=len(records),
                sum_by_core_sample_size=dict(sorted(hist.items())),
                source_word_sets={'+'.join(k):v for k,v in sorted(sources.items())},
                observed_members_per_core={key:len(items) for key,items in sorted(records.items())},
                outside_trivalent_and_three_large_per_core={key:n for key,n in sorted(owned.items()) if n},
                contact_profile_groups=len(classes),facet_and_site_groups=len({k[:2] for k in classes}),
                core_profile_counts=[dict(faces=n,sites=s,components=c,cores=v,observed_maps=expanded[n,s,c])
                                     for (n,s,c),v in sorted(classes.items())],
                complete_example=example)
if __name__=='__main__':
    d=run();atomic_json(DATA/'parquet-pass-b-union'/'core-example.json',d)
    print(d['physical_maps'],d['underlying_cores'],d['facet_and_site_groups'],d['contact_profile_groups'])
    print(d['source_word_sets'],d['complete_example']['core_id'],d['complete_example']['all_mask_orbits'])
