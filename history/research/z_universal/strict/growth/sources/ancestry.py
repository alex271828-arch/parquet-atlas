"""Which generated types can be reached without leaving pass Z?"""
from collect import *
from saturate import tag,rows,inventory
from seed_boundary import signature
def audit(folder):
    seen={}
    sig={}
    info={}
    for path in (folder/'generation/types.jsonl',folder/'boundary/no-z.jsonl'):
        for r in rows(path):
            f=r['faces']
            k=tag(f)
            info[k]=inventory(f)
            sig[k]=signature(f)
    table={r['child']:r['reductions'] for r in rows(folder/'inverses.jsonl')}
    for k in info.keys()-table.keys():seen[k]=2
    for k in sorted(table,key=lambda c:info[c][-1]):
        if not table[k]:seen[k]=1
        else:
            seen[k]=0
            for g in table[k]:
                t=g['parent']
                require(info[t][-1]<info[k][-1],'vertex count')
                seen[k]|=seen[t]
    flags={1:'Z_core_only',2:'outside_only',3:'either'}
    weights=Counter(flags[seen[k]] for k in table)
    outside=[k for k in table if seen[k]==2]
    e=min(outside,key=lambda k:(info[k][-1],len(sig[k]),sig[k],k))
    record=dict(totals=weights,by_d={d:dict(Counter(flags[seen[k]] for k in table if info[k][1]==d)) for d in range(13)},
                example=dict(child=e,signature=sig[e],vertices=info[e][-1],parents={g['parent']:sig[g['parent']] for g in table[e]}))
    from inverses import parents
    # A contraction can never create Z, so remaining in pass Z is hereditary
    # on the way from a child to a given parent containing a Z.
    internal={k for k in table if all(q['parent'] not in table for q in table[k])}
    known=set(internal)
    for k in sorted(table,key=lambda c:info[c][-1]):
        if any(t['parent'] in known for t in table[k]):known.add(k)
    require(known==table.keys(),'missing internal descendant')
    boundary=rows(folder/'boundary/no-z.jsonl')
    b={tag(r['faces']):parents(r['faces'])['reductions'] for r in boundary}
    require(all(q['parent'] in b for pairs in b.values() for q in pairs),'boundary not closed')
    used={q['parent'] for t in table.values() for q in t if q['parent'] in b}
    while True:
        enlarged=used|{q['parent'] for k in used for q in b[k]}
        if enlarged==used:break
        used=enlarged
    outside_roots={k for k in used if not b[k]}
    inside_roots={k for k,t in table.items() if not t}
    record.update(internal_cores=len(internal),extra_internal=len(internal-inside_roots),
                  outside_ancestors=len(used),outside_roots=len(outside_roots),
                  all_no_Z_roots=sum(not t for t in b.values()))
    with (folder/'internal-cores.jsonl').open('w') as stream:
        for r in rows(folder/'generation/types.jsonl'):
            k=tag(r['faces'])
            if k in internal:
                print(json.dumps(dict(**r,loses_last_Z=k not in inside_roots),separators=(',',':')),file=stream)
    with (folder/'external-parents.jsonl').open('w') as stream:
        for r in boundary:
            k=tag(r['faces'])
            print(json.dumps(dict(id=k,ancestor=k in used,parents=b[k],faces=r['faces']),separators=(',',':')),file=stream)
    print(weights,len(internal),len(outside_roots))
    (folder/'ancestry.json').write_text(json.dumps(record,indent=2)+'\n')
if __name__=='__main__':
    audit(Path(sys.argv[1]))
