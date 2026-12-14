"""Minimal simultaneous contractions and the sizes of their inverse steps.

The generator covers() only needs a realizable child. The driver is an
optional structural measurement on recorded maps, never an exhaustion.
"""
from collections import Counter
import gzip
import json
from pathlib import Path

from flint import fmpz_mat
import networkx as nx
from propagation import compress, forced, lifted_columns, variables
from reduce_maps import edges, kind, signature, quotient, key, direct_length_test, zero_sets


def check(ok):
    if not ok:
        raise ValueError('invalid contraction certificate')


def dimension(faces):
    c,z,p=variables(faces)
    if not z and not p:
        return len(set(c.values()))
    cols=lifted_columns(dict.fromkeys(c.values()),z,p)
    matrix=fmpz_mat([row for pair in cols.values() for row in pair])
    rank=matrix.rank()
    check(rank%2==0)
    return len(cols)-rank//2


def covers(faces):
    """The minimal nonempty zero sets giving three-dimensional parents."""
    c,z,p=variables(faces)
    bits,sinks,_=compress(c,z,p)
    cols=lifted_columns(bits,z,p)
    sets=set()
    for sink in sinks:
        off=forced(bits,z,cols,sink)
        zero=frozenset(e for e,v in c.items() if bits[v] in off)
        if sum(sum(e not in zero for e in edges(v))>=3 for v,_ in faces)>=4:
            sets.add(zero)
    for s in sorted(sets,key=lambda x:(len(x),sorted(x))):
        if not any(t<s for t in sets):
            parent=quotient(faces,s)
            check(parent and direct_length_test(parent,{e for v,w in parent for e in edges(v)}))
            yield s,parent


def old_masks(faces):
    """Independent small control only. Avoid this in ordinary searches."""
    found=set()
    for s in sorted(map(frozenset,zero_sets(faces)),key=len):
        if any(t<s for t in found):
            continue
        f=quotient(faces,s)
        if f and direct_length_test(f,{e for v,w in f for e in edges(v)}):
            found.add(s)
    return found


def profile(faces,zero):
    g=nx.Graph()
    g.add_edges_from(zero)
    groups=sorted(map(sorted,nx.connected_components(g)))
    vertex={v:i for i,C in enumerate(groups) for v in C}
    info=[dict(vertices=C,faces=[],ends=0,cuts=0,angles=[]) for C in groups]
    blocks=nx.Graph()
    blocks.add_nodes_from(zero)
    active=set()
    for vs,w in faces:
        gone=[e for e in edges(vs) if e in zero]
        if len(gone)>=2:
            nx.add_path(blocks,gone)
        if len(gone)==len(vs):
            info[vertex[vs[0]]]['faces'].append(kind(w))
        elif len(gone)==2:
            for e in gone:
                info[vertex[e[0]]]['ends']+=1
            if kind(w)=='Z':
                active.update(gone)
        else:
            if gone:
                check(len(gone)==1 and kind(w)=='Z')
                active.update(gone)
                info[vertex[gone[0][0]]]['cuts']+=1
            seen=set()
            for v,a in zip(vs,w):
                if v in vertex and vertex[v] not in seen:
                    seen.add(vertex[v])
                    info[vertex[v]]['angles'].append(3 if gone else a)
    for i in info:
        a=i['angles']
        h=12-2*a.count(3)-3*a.count(4)-4*a.count(5)-4*a.count(6)
        k=i['faces'].count('P')
        m=len(i['vertices'])
        check(2*k<=h and m<=h+a.count(5)+3*k<=15)
        check(i['ends']+i['cuts']+sum(3 if r=='P' else 1 if r=='T' else 2
                                     for r in i['faces'])==2*(m-1))
    parts=list(nx.connected_components(blocks))
    check(len(parts)==1 or all(active & C for C in parts))
    return info,len(parts)


def audit_recorded(out,check_masks=False):
    from compare import ARCHIVE, audit
    with gzip.open(ARCHIVE,'rt') as stream:
        recorded=json.load(stream)['types']
    maps={}
    for r in recorded.values():
        f=r['faces']
        p,u,rect=audit(f)
        if rect and p+u<=9:
            maps[key(f)]=f
    queue=list(maps)
    targets=len(queue)
    costs={k:dimension(f) for k,f in maps.items()}
    steps=[]
    gap_count,chain_count,blocks,fibers,selected=Counter(),Counter(),Counter(),Counter(),Counter()
    for code in queue:
        fs=maps[code]
        possible=list(covers(fs))
        if check_masks:
            check({s for s,p in possible}==old_masks(fs))
        if not possible:
            continue
        chain_count['reducible']+=1
        choices=[]
        for zero,parent in possible:
            k=key(parent)
            if k not in maps:
                queue.append(k)
                maps[k]=parent
                costs[k]=dimension(parent)
            d=costs[code]-costs[k]
            fv,b=profile(fs,zero)
            sig=signature(parent)
            added=signature(fs).count("P")-sig.count("P")
            check(1<=d<=1+2*added)
            check(added==sum(i['faces'].count('P') for i in fv))
            check(2*(b-1)<=2*costs[k]+sig.count('T')-sig.count('P')-6)
            gap_count[added,d]+=1
            blocks[b]+=1
            fibers.update(len(i['vertices']) for i in fv)
            choices.append((added,d,max(len(i['vertices']) for i in fv)))
            steps.append(dict(child=code,parent=k,zero=sorted(zero),added_P=added,gap=d,
                              blocks=b,local=fv))
        selected[min(choices)]+=1
    report=dict(scope="Minimal zero sets on the recorded residual maps and their parents",
                targets=targets,all_maps=len(queue),reducible=chain_count['reducible'],steps=len(steps),
                added_P_by_dimension_gap={f"{k},{d}":n for (k,d),n in sorted(gap_count.items())},
                blocks=dict(sorted(blocks.items())),fiber_sizes=dict(sorted(fibers.items())),
                best_by_map={f"{k},{d},{m}":n for (k,d,m),n in sorted(selected.items())})
    print(report)
    out.mkdir(parents=True,exist_ok=True)
    (out/'elementary.json').write_text(json.dumps(report,indent=2)+'\n')
    with (out/'elementary-steps.jsonl').open('w') as stream:
        for row in steps:
            print(json.dumps(row,separators=(',',':')),file=stream)
    with (out/'elementary-maps.jsonl').open('w') as stream:
        for k,f in maps.items():
            print(json.dumps(dict(code=k,faces=f,dimension=costs[k]),separators=(',',':')),file=stream)


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-masks',action='store_true',help='Independently verify every minimal support by enumeration')
    args=parser.parse_args()
    audit_recorded(Path(__file__).resolve().parents[4]/'output/z-universal/strict/reductions',args.check_masks)
