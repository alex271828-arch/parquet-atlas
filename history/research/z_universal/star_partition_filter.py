"""Propagate necessary incidence conditions for many vertex inventories simultaneously.

One bit is one exact multiplicity vector. Every deletion is either unsupported
adjacency across an edge, missing support for a positive star sector, or a
shortage of facets to fit their demanded numbers of sectors.
"""
from collections import Counter,defaultdict
from time import monotonic
from pathlib import Path
from argparse import ArgumentParser
import json
from collars import CollarTable,diagram,pack
from collar_inventory import vertex_type,face_type,role
from eight_collars_balance import canonical_edge,left,right


def thresholds(profiles,star_i):
    # >= k bitsets for each vertex multiplicity.
    result=[]
    for i in range(len(star_i)):
        maxn=max(v[i] for v in profiles)
        entries=[bytearray((len(profiles)+7)//8) for _ in range(maxn+1)]
        for j,v in enumerate(profiles):entries[v[i]][j//8]|=1<<(j%8)
        masks=[int.from_bytes(b,'little') for b in entries]
        for j in reversed(range(maxn)):masks[j]|=masks[j+1]
        result.append(masks)
    return result


def support(rows,stars,profiles,inventory,*,grouped_obliques=False):
    if not profiles:
        return [0]*len(rows),[(0,0)]
    slots={s:i for i,s in enumerate(stars)}
    ge=thresholds(profiles,slots)
    full=ge[0][0]
    alive=[full]*len(rows)
    required=defaultdict(list);kinds={k:[] for k in inventory};inc=[]
    signed=defaultdict(list)
    for f,row in enumerate(rows):
        fans=row['fans'];kind=face_type(fans);kinds[kind].append(f)
        counts=Counter(vertex_type(w) for w in fans)
        for s,n in counts.items():
            i=slots[s]
            alive[f]&=ge[i][n] if n<len(ge[i]) else 0
        for w in set(map(role,fans)):required[w].append(f)
        records=[]
        for j,b in enumerate(fans):
            a=fans[j-1]
            this=canonical_edge(a,b)
            other=canonical_edge(right(b),left(a))
            sign=row['edge_cells'][j]
            signed[this].append((sign,f))
            records.append((other,sign))
        inc.append(records)
    # For each target sector, its positive count needs at least one suitable facet.
    sectors=[]
    for i,s in enumerate(stars):
        if len(ge[i])==1:continue
        for j in range(len(s)):
            sectors.append((ge[i][1],required[role(s[j:]+s[:j])]))
    def union(fs):
        ans=0
        for f in fs:ans|=alive[f]
        return ans
    def reduce_edges():
        supply={}
        for rec in set(x for s in inc for x in s):
            target,mask=rec
            supply[rec]=union({f for side,f in signed[target] if side&mask})
        for f,rec in enumerate(inc):
            for sig in rec:alive[f]&=supply[sig]
    def reduce_budget(live):
        for e,fs in sectors:live&=(~e|union(fs))
        for kind,fs in kinds.items():
            if not (grouped_obliques and kind=='A'):
                live&=union(fs)
        return live
    def availability():return (sum(x.bit_count() for x in alive),live.bit_count())
    live=full;trace=[]
    while True:
        before=availability()
        reduce_edges();live=reduce_budget(live)
        for f in range(len(alive)):alive[f]&=live
        trace.append(availability())
        if before==trace[-1]:break
    return alive,trace


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('profiles',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--bins',type=int,default=64)
    args=p.parse_args()
    src=json.loads(args.profiles.read_text());tab=CollarTable(src['inventory'])
    raw=dict((r,k) for k,r in tab.enumerate())
    rings=sorted(raw,key=lambda r:-len(r))
    D,_=diagram(rings,args.bins,sum(len(r)==5 for r in rings))
    rows=pack(D)
    t=monotonic()
    alive,trace=support(rows,src['stars'],src['profiles'],src['inventory'])
    print('rows',len(rows),'profiles',len(src['profiles']),'trace',trace,'time',monotonic()-t,flush=True)
    # Store compact per-row bitsets, including the stable association to input star vectors.
    counts=dict(angular_by_face=dict(Counter(raw.values())),
                fold_by_face=dict(Counter(raw[r] for r in D)),
                angular_collars=len(raw),fold_survivors=len(D),
                complete_star_profiles=len(src['profiles']))
    args.output.write_text(json.dumps(dict(inventory=src['inventory'],stars=src['stars'],bins=args.bins,
                                     counts=counts,
                                     rows=rows,allowed=[hex(m) for m in alive],trace=trace),separators=(',',':'))+'\n')


if __name__=='__main__':main()
