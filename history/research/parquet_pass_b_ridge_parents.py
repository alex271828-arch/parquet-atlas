"""Reverse rectangular edge bevels, vertex splits and rectangular prism bands on labelled spherical maps.

Recipes use only darts of the canonical parent. Replaying an edge in the genealogy
uses the parent's incidence and labels, independently of the saved child.
"""
from collections import Counter
import gzip
import json
from hashlib import sha256

from parquet_pass_b_vertex_parents import OUT, clip, simple_pass
from parquet_sixty_q27_contract_maps import canonical
from parquet_sixty_q27_core_geometry import CoreTopology, _cycles
from parquet_sixty_q27_core_geometry_control import dart_alignment
from parquet_sixty_trivalent_sweep import atomic_json, fingerprint


def face_topology(code):
    a, n, o = zip(*code)
    fs = _cycles(n)
    vs = _cycles([n[o[s]] for s in range(len(n))])
    vertex = {d: i for i,v in enumerate(vs) for d in v}
    face = {d: i for i,f in enumerate(fs) for d in f}
    return a,n,o,fs,vs,vertex,face


def compact(labels,n,o,discard):
    old = [i for i in range(len(n)) if i not in discard]
    pos = {d:i for i,d in enumerate(old)}
    return tuple((labels[d],pos[n[d]],pos[o[d]]) for d in old),pos


def close_pair(code,i,j):
    a,n,o = map(list,zip(*code))
    corners = [n[i],n[j]]
    for d in (i,j):
        n[n.index(d)] = n[d]
        a[n[d]] = 3
    raw,pos = compact(a,n,o,{i,j})
    return raw,[pos[d] for d in corners]


def remove_bevel(code,face,start):
    a,n,o = map(list,zip(*code))
    x,y,z,w = face[start:]+face[:start]
    left,right = o[y],o[w]
    ends = (o[x],o[z])
    for d in ends:
        n[n.index(d)] = n[d]
        a[n[d]] = 3
    o[left],o[right] = right,left
    raw,pos = compact(a,n,o,set(face)|set(ends))
    return raw,[pos[left]]


def remove_band(code,strip):
    a,n,o = map(list,zip(*code))
    ring = []
    discard = set()
    for s in strip:
        t = n[s]
        edge,opp = o[t],o[n[n[t]]]
        ring.append(edge)
        o[edge],o[opp] = opp,edge
        discard.update((s,t,n[t],n[n[t]]))
    raw,pos = compact(a,n,o,discard)
    return raw,[pos[d] for d in ring]


def diagonal_merges(code):
    a,n,o,fs,vs,vertex,face = face_topology(code)
    corners = [{vertex[k] for k in f} for f in fs]
    previous = {d:i for i,d in enumerate(n)}
    for i,j in enumerate(o):
        if i>=j or a[i]!=3 or a[j]!=3 or a[n[i]]!=3 or a[n[j]]!=3:
            continue
        if len(vs[vertex[i]])<4 or len(vs[vertex[j]])<4:
            continue
        if len(corners[face[i]] & corners[face[j]])!=2:
            continue
        labels,succ=list(a),list(n)
        labels[n[i]]=labels[n[j]]=6
        succ[previous[i]],succ[previous[j]]=n[j],n[i]
        raw,pos=compact(labels,succ,o,{i,j})
        yield 'diagonal',raw,[pos[n[i]],pos[n[j]]]


def proposals(code):
    a,n,o,fs,vs,vertex,face = face_topology(code)
    rects = {i for i,f in enumerate(fs) if len(f)==4 and all(a[d]==4 for d in f)}
    for i,j in enumerate(o):
        if i<j and a[i]==a[j]==a[n[i]]==a[n[j]]==6:
            yield 'split',*close_pair(code,i,j)
    for i in sorted(rects):
        f = fs[i]
        if any(len(vs[vertex[s]])!=3 for s in f):continue
        for start in (0,1):
            x,y,z,w = f[start:]+f[:start]
            ends = o[x],o[z]
            if all(a[d]==a[n[d]]==6 for d in ends):
                yield 'bevel',*remove_bevel(code,f,start)
    seen=set()
    for i in sorted(rects):
        for v in fs[i][:2]:
            trace=[]
            cur=v
            while face[cur] in rects and cur not in seen:
                trace.append(cur)
                across=n[n[cur]]
                seen.update((cur,across))
                cur=o[across]
            strip={face[r] for r in trace}
            if cur!=v or len(trace)<3 or len(strip)!=len(trace):continue
            side=[n[r] for r in trace]
            other=[n[n[r]] for r in side]
            rims=[{vertex[r] for r in s} for s in (side,other)]
            if len(rims[0])!=len(trace) or len(rims[1])!=len(trace) or rims[0]&rims[1]:continue
            if any(face[o[d]] in strip for d in side+other):continue
            yield 'band',*remove_band(code,trace)


def ordered_cycle(code,edges):
    _,n,o,_,_,v,_=face_topology(code)
    by_vertex={v[d]:d for d in edges}
    assert len(edges)==len(by_vertex)
    cycle=[min(edges)]
    for _ in edges[1:]:
        cycle.append(by_vertex[v[o[cycle[-1]]]])
    assert set(cycle)==set(edges) and v[o[cycle[-1]]]==v[cycle[0]]
    return cycle


def grow(parent,recipe):
    kind=recipe['move']
    if kind=='clip':return clip(parent,recipe)
    a,n,o=map(list,zip(*parent))
    if kind=='diagonal':
        p,q=recipe['darts']
        assert a[p]==a[q]==6
        i,j=len(n),len(n)+1
        pre,other=n.index(p),n.index(q)
        n[pre],n[other]=i,j
        n.extend((q,p))
        a[p]=a[q]=3
        a.extend((3,3));o.extend((j,i))
    elif kind=='split':
        p,q=recipe['darts']
        assert a[p]==a[q]==3
        ip,iq=len(n),len(n)+1
        for d,i,j in ((p,ip,iq),(q,iq,ip)):
            n[n.index(d)]=i
            n.append(d)
            a[d]=6;a.append(6);o.append(j)
    elif kind=='bevel':
        d,=recipe['darts']
        e=o[d]
        # Third face of each trivalent endpoint, using the vertex rotation next(twin).
        g,h = n[o[n[d]]],n[o[n[e]]]
        assert a[g]==a[h]==3
        x,y,z,w,u,v=range(len(n),len(n)+6)
        for c,i in ((g,u),(h,v)):
            n[n.index(c)] = i
            a[c]=6
        n.extend((y,z,w,x,g,h))
        a.extend((4,4,4,4,6,6))
        o[d],o[e]=y,w
        o.extend((u,d,v,e,x,z))
    else:
        assert kind=='band'
        cycle=recipe['darts'];m=len(cycle);start=len(n)
        for i,d in enumerate(cycle):
            e=o[d]
            x,y,z,w=[start+4*i+j for j in range(4)]
            o[d],o[e]=x,z
            n.extend((y,z,w,x))
            o.extend((d,start+4*((i-1)%m)+3,e,start+4*((i+1)%m)+1))
            a.extend((4,4,4,4))
    return canonical(a,n,o)


def inspect(code,known=None,moves=proposals):
    found={}
    for kind,raw,marks in moves(code):
        c=canonical(*zip(*raw)); key=fingerprint(c)
        if key in found or (known is not None and key not in known):continue
        try:
            t=CoreTopology(c)
            # Exclude multiple edges and repeated facet adjacency in abstract parents.
            if any(len({t.fid[t.twin[d]] for d in f})!=len(f) for f in t.faces):continue
            if any(len({t.vid[t.twin[d]] for d in s})!=len(s) for s in t.stars):continue
        except ValueError:
            continue
        align,reflected=dart_alignment(raw,c)
        if kind in ('bevel','band') and reflected:marks=[raw[d][1] for d in marks]
        marks=[align[d] for d in marks]
        if kind=='band':marks=ordered_cycle(c,marks)
        if kind=='bevel':marks=[min(marks[0],c[marks[0]][2])]
        if kind in ('split','diagonal'):marks.sort()
        rec=dict(move=kind,darts=marks)
        assert grow(c,rec)==code,(kind,marks)
        found[key]=(c,rec)
    return found


def census():
    codes=json.loads(gzip.decompress((OUT/'residual-core-codes.json.gz').read_bytes()))
    rows={}
    for uid,raw in codes.items():
        code=tuple(map(tuple,raw))
        hits=inspect(code,known=codes)
        if hits:rows[uid]={p:r for p,(_,r) in hits.items()}
    counts=Counter(v['move'] for ps in rows.values() for v in ps.values())
    atomic_json(OUT/'ridge-core-arrows.json',dict(source='residual-core-codes.json.gz',
                source_sha256=sha256((OUT/'residual-core-codes.json.gz').read_bytes()).hexdigest(),
                within_census_children=len(rows),arrow_counts=counts,child_to_parent=rows))
    print('arrows',len(rows),counts,flush=True)


def compound():
    source=OUT/'vertex-parent-families.json'
    ledger=json.loads(source.read_bytes())
    bases={r['key']:tuple(map(tuple,r['darts'])) for r in ledger['roots']}
    allcodes=dict(bases)
    links={}
    terminal={}
    def reduce(uid):
        if uid in terminal:return terminal[uid]
        code=allcodes[uid]
        # Try all immediately eligible caps, then local ridge operations.
        cap,rec=simple_pass(code,(3,4,5))
        if rec is None:
            opts=inspect(code)
        else:
            opts={fingerprint(cap):(cap,dict(move='clip',**rec))}
        if not opts:
            terminal[uid]=uid
            return uid
        # Prioritize existing bases, then the smallest parent and its canonical key.
        p=min(opts,key=lambda k:(k not in bases,len(opts[k][0]),k))
        c,r=opts[p];allcodes[p]=c
        assert (len(_cycles([v[1] for v in c])),len(c)) < (len(_cycles([v[1] for v in code])),len(code))
        links[uid]=dict(parent=p,**r)
        terminal[uid]=reduce(p)
        return terminal[uid]
    weights=Counter();counts=Counter()
    rootmap={}
    for row in ledger['roots']:
        uid=row['key'];target=reduce(uid)
        rootmap[uid]=target;weights[target]+=row['pp_types'];counts[target]+=row['cores']
    roots=[dict(key=k,cores=counts[k],pp_types=v,darts=allcodes[k]) for k,v in weights.most_common()]
    kinds=Counter(q['move'] for q in links.values())
    output=dict(source_sha256=sha256(source.read_bytes()).hexdigest(),apex_parent_count=len(bases),
                founder_count=len(roots),construction_moves=kinds,roots=roots,
                apex_to_founder=rootmap,parent_of=links)
    atomic_json(OUT/'ridge-parent-families.json',output)
    print('compound',len(bases),len(roots),kinds,flush=True)


def diagonal_chapter(source_name='ridge-parent-families.json', output_name='diagonal-parent-families.json'):
    source=OUT/source_name
    ledger=json.loads(source.read_bytes())
    bases={r['key']:tuple(map(tuple,r['darts'])) for r in ledger['roots']}
    # When several routes leave a map, first use a census root or an ancestor
    # previously reached from another starting map, then break ties canonically.
    allcodes=dict(bases)
    links={}
    terminal={}
    def reduce(uid):
        if uid in terminal:return terminal[uid]
        code=allcodes[uid]
        p,recipe=simple_pass(code,(3,4,5))
        if recipe:
            opt={fingerprint(p):(p,dict(move='clip',**recipe))}
        else:
            opt=inspect(code)
            opt.update(inspect(code,moves=diagonal_merges))
        if not opt:
            terminal[uid]=uid
            return uid
        parent=min(opt,key=lambda k:(k not in allcodes,len(opt[k][0]),k))
        p,r=opt[parent]
        allcodes[parent]=p
        links[uid]=dict(parent=parent,**r)
        terminal[uid]=reduce(parent)
        return terminal[uid]
    weights=Counter();counts=Counter();rootmap={}
    for row in sorted(ledger['roots'],key=lambda r:len(r['darts'])):
        uid=row['key'];key=reduce(uid)
        rootmap[uid]=key;weights[key]+=row['pp_types'];counts[key]+=row['cores']
    roots=[dict(key=k,cores=counts[k],pp_types=v,darts=allcodes[k]) for k,v in weights.most_common()]
    assert sum(weights.values())==30_335_900 and sum(counts.values())==6373
    kinds=Counter(q['move'] for q in links.values())
    output=dict(source_sha256=sha256(source.read_bytes()).hexdigest(),ridge_founders=len(bases),
                founder_count=len(roots),construction_moves=kinds,roots=roots,
                ridge_to_founder=rootmap,parent_of=links)
    atomic_json(OUT/output_name,output)
    print('diagonal',len(bases),len(roots),kinds,flush=True)


if __name__=='__main__':
    import sys
    if 'census' in sys.argv:census()
    if 'compound' in sys.argv:compound()
    if 'diagonal' in sys.argv:diagonal_chapter()
    if 'cap-diagonal' in sys.argv:
        diagonal_chapter('cap-ridge-parent-families.json','cap-diagonal-parent-families.json')
