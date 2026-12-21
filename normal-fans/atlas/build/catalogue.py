"""Export a static atlas of maximal placements and exact assembly addresses.

Run with Python 3.10+ using the data in build/inputs.
No external Python dependencies. Intended to run with assertions enabled.
"""
from pathlib import Path
from base64 import b64encode,b64decode
import gzip
import sys, csv, json, math, zlib
from collections import Counter
from functools import reduce
from operator import or_

HERE = Path(__file__).resolve().parent
OUT = HERE / 'inputs'
PP = OUT / 'pp-assembly'
DATA = HERE.parent / 'site/data'
sys.path.insert(0, str(PP))
from routes import Routes, STRIP, PRISM
from algebra import bit_indices, canon, orbit, accepts
from tiles import rings
import exceptional

if not __debug__:
    raise RuntimeError('Run with assertions enabled')


def exceptional_lengths(h, walls, code, cert):
    """Transport canonical edge lengths across a dart isomorphism, including reflection."""
    exceptional.verify(code, cert)
    original = []
    for s in h.stars:
        live = [d for d in s if walls >> h.id[d] & 1]
        if len(live)>2:
            original += live[-1:] + live[:-1]
    k,n,o = zip(*h.contract(walls, False))
    prev = {v:i for i,v in enumerate(n)}
    rev = [n[o[prev[d]]] for d in range(len(k))]
    for order,twin,flip in [(n,o,False),(prev,rev,True)]:
        for r in range(len(k)):
            if k[r]!=code[0][0]: continue
            ix, queue = {r:0}, [r]
            for i,d in enumerate(queue):
                a,b = order[d],twin[d]
                for e in (a,b):
                    if e not in ix:
                        ix[e] = len(queue)
                        queue.append(e)
                if (k[d],ix[a],ix[b])!=code[i]: break
            else:
                result = {}
                weights = iter(cert)
                for j,(_,_,p) in enumerate(code):
                    if p<j: continue
                    a,b = next(weights)
                    L = a+b*math.sqrt(5)
                    d,t = queue[j],queue[p]
                    if flip: d,t = prev[d],prev[t]
                    for e in bit_indices(h.path(original[d],original[t])):
                        assert e not in result
                        result[e] = L
                assert sorted(result)==list(bit_indices(walls))
                return [result[i] for i in sorted(result)]
    raise AssertionError('No canonical metric transport')


def address_table(a, b, j, row):
    """Build a sparse chunk directory and count exactly within each host."""
    full = (1<<len(b['bits']))-1
    by_caps = {h:tuple(p[0] for p in places) for h,places in row.items()}
    partial = set(by_caps.values())-{(full,)}
    stats = Counter()
    # A single bit represents a maximal placement of any of the restricted hosts.
    caps = sorted({m for masks in partial for m in masks})
    if caps:
        places = {t:sum(1<<caps.index(m) for m in t) for t in partial}
        tables=[]
        for offset in (0,10,20):
            v=[(1<<len(caps))-1]
            for p in range(offset,offset+10):
                keep=sum(1<<i for i,m in enumerate(caps) if m>>p&1)
                v += [q & keep for q in v]
            tables.append(v)
        x,y,z=tables
    chunks=[]
    for i,(offset,size) in enumerate(b.get('chunks',[])):
        masks=a.masks(j,i)
        if caps: stats.update(x[m&1023]&y[m>>10&1023]&z[m>>20] for m in masks)
        chunks.append([offset,size,masks[-1]])
    tally={(full,):b['types']}
    for t in partial:
        tally[t] = sum(n for flags,n in stats.items() if flags & places[t])
        assert tally[t] > 0
    return chunks,{h:tally[t] for h,t in by_caps.items()}


def write(fname,obj):
    # Script payloads allow an unpacked site to run over file: with no server.
    data=json.dumps(obj,separators=(',',':'),ensure_ascii=False).encode()
    raw=b64encode(zlib.compress(data,9)).decode()
    (DATA/(fname+'.js')).write_text("window.PP"+fname.capitalize()+"='"+raw+"';\n")
    print(fname,len(data),'bytes ->',len(raw),'base64',flush=True)


def legacy_catalogue(routes):
    a=routes.a
    table,branch={},{}
    proof=json.loads((PP/'lengths.json').read_text())
    metric_start=len(a.blocks)-len(proof)+1
    # Keep the research IDs, including their gaps. The last 155 types are
    # already reduced, so extend the core index in their stable PP order.
    last_core=max(b['core'] or 0 for b in a.blocks)
    assert last_core==9978 and metric_start==7542
    rows={h:[] for h in a.hosts}
    aux={STRIP:67645734911,PRISM:60129279999}
    totals=Counter()
    for j,(b,row) in enumerate(zip(a.blocks,routes.data,strict=True),1):
        if j%1000==0: print('Processed',j,'blocks',flush=True)
        chunks,counts=address_table(a,b,j,row)
        ordinary=b['mode']!='exceptional'
        c=a.hosts[b['host']].contract(b['constant'])
        nh=len(list(rings([t[1] for t in c])))
        stats=[2+len(c)//2-nh,len(c)//2,nh]
        core,mode=b['core'],b['mode']
        if not ordinary:
            assert core is None and b['types']==1 and b['gen']==[0] and not b['bits']
            core,mode=last_core+1+j-metric_start,'fixed'
        block=dict(id=j,core=core,mode=mode,gen=sorted(b['gen']),group=b['group'],
                   types=b['types'],start=b['start'],chunks=chunks,stats=stats)
        table[j]=block
        for name,positions in row.items():
            h=a.hosts[name]
            allwalls=aux.get(name,(1<<(len(h.o)//2))-1)
            totals[name]+=counts[name]
            routes_here=[]
            for cap,base,extra in positions:
                assert h.contract(base)==c
                u=base|sum(extra)
                assert not u & ~allwalls
                assert len(extra)==cap.bit_count()
                assert h.contract(u)==a.assemble(j,cap)
                assert accepts(b['gen'],cap) and reduce(or_,[g for g in b['gen'] if g&cap==g])==cap
                if u==allwalls:
                    assert name not in branch
                    branch[name] = [j, len(routes_here), a.identify(j,cap)]
                pkt={d:list(bit_indices(t)) for d,t in zip(bit_indices(cap),extra,strict=True)}
                place=dict(cap=cap,base=list(bit_indices(base)),extra=pkt)
                if not ordinary: place['weights']=exceptional_lengths(h,base,c,proof[j-metric_start])
                routes_here.append(place)
            rows[name].append(dict(id=j,n=counts[name],pos=routes_here))
    assert totals=={r['host']:int(r['finite_types']) for r in csv.DictReader((PP/'hosts.csv').open())}
    assert len(branch)==141 and sum(map(len,rows.values()))==15369
    assert sum(len(q['pos']) for row in rows.values() for q in row)==15712
    assert sum(b['types'] for b in table.values())==53319718
    assert len({b['core'] for b in table.values()})==len(table)==7696
    print('verified counts, core and maximal contractions, certificates and top addresses',flush=True)

    (DATA/'addresses.js').write_text("window.PPAddresses='"+b64encode(a.index).decode()+"';\n")
    return dict(blocks=[None,*table.values()],routes=rows,tops=branch,step=a.chunk)


def hosts(routes):
    from hosts import build_hosts,place_special
    hf=build_hosts()
    info={r['fan']:r for r in csv.DictReader((OUT/'maximal-parquet-fans.csv').open())}
    assert len(hf)==141
    for code,f in hf.items():
        hn=f['source']
        h=routes.a.hosts[hn]
        cells=list(rings([h.n[d] for d in h.o]))
        cell={d:i for i,s in enumerate(cells) for d in s}
        f['faces']=[[cell[d] for d in s] for s in h.stars]
        f.update(code=code,category=info[code]['class'] if code in info else 'Shortened',
                 words=info[code]['face_words'] if code in info else '',atlas=info.get(code,{}).get('atlas'))
        assert f['edges']==[[h.node[d],h.node[o],cell[d],cell[o]] for d,o in enumerate(h.o) if d<o]
        mask=f.pop('mask')
        if hn in (STRIP,PRISM):
            assert mask=={STRIP:67645734911,PRISM:60129279999}[hn]
            for row in routes.data:
                for _,m,_ in row.get(hn,[]):assert place_special(hn,m)==m
        f['active']=list(bit_indices(mask))
        k,n,o=zip(*h.contract(mask,False))
        f['stats']=[len(list(rings([n[d] for d in o]))),len(k)//2,len(list(rings(n)))]
        if code in info: assert f['stats']==[int(info[code][a]) for a in ('vertices','edges','faces')]
    write('hosts',dict(sorted(hf.items())))


SHIFT = OUT/'pp-shift'
sys.path.insert(0, str(SHIFT))
import cap as change
from broader import extra as reductions
from deletion import below
from algebra import Host, act
from probe import union, mask

def on_core(h, base, packets, key):
    """Label a wall packet by the sectors of the reduced core that it cuts."""
    raw = h.contract(base, False)
    f = change.to_canonical(raw, key)
    address = {}
    for d, x in enumerate(change.live(h,base)):
        if raw[d][0] == 3:
            y = h.turn(x,-120)
            if y is not None:
                address[y] = f[d]
    ports = {}
    for r in packets:
        q = tuple(sorted(j for x,j in address.items() if r >> h.id[x] & 1))
        assert q and q not in ports
        ports[q] = r
    return ports

def reduce_placement(h, pos, key):
    """Perform the extended reductions in the embedding of the old core."""
    u = mask(pos['base'])
    H = change.chamber(Host(h.contract(u,False)))
    idx = change.live(h,u)
    fine = [h.path(idx[d],idx[r]) for d,r in enumerate(H.o) if d<r]
    assert sum(fine) == u == union(fine)
    add = [union(fine[d] for d in bit_indices(m)) for kind,m in reductions(H)]
    base = u ^ sum(add)
    packets = add + [mask(pos['extra'][str(i)]) for i in bit_indices(pos['cap'])]
    return base, on_core(h,base,packets,key)

def slices(b, old, key, keys):
    """A setting of the new sites fixes one former family, up to symmetry."""
    n = b['new']
    result = {}
    for j in old:
        member = change.B[j-1]
        h = change.M[member['host']]
        H = change.chamber(Host(h.contract(member['constant'],False)))
        _,_,w,k,_ = change.lift(j-1,list(reductions(H)),key)
        loc = [keys.index(q) for q in w]
        assert set(loc[k:]) == set(range(n,len(keys)))
        for g in b['group']:
            setting = mask(g[t] for t in loc[:k])
            perm = [g[t] for t in loc[k:]]
            j0, p0 = result.setdefault(setting, [j,perm])
            assert j0 == j and [p0.index(t) for t in perm] in member['group']
    assert {j for j,p in result.values()} == set(old)
    return result

def placements(hname, members, b, key, keys, lookup):
    """Union the embeddings, close under core symmetries, keep maximal caps."""
    h = change.M[hname]
    positions = {}
    for j, r in members.items():
        for p in r['pos']:
            base, ports = reduce_placement(h,p,key)
            parts = {keys.index(q):v for q,v in ports.items()}
            for perm in b['group']:
                cap = mask(perm[t] for t in parts)
                if cap in positions: continue
                assert below(b,cap)==cap
                positions[cap] = dict(cap=cap,base=list(bit_indices(base)),
                    extra={perm[t]:list(bit_indices(v)) for t,v in parts.items()})
    result = [p for m,p in sorted(positions.items())
              if not any(m != t and m&t==m for t in positions)]
    # Prove equality of the labelled ideals of attainable choices, both ways.
    for v,(j,perm) in lookup.items():
        prev = members.get(j,{}).get('pos',[])
        for p in prev:
            m = v | act(p['cap'],perm)
            assert any(t['cap']&m==m for t in result), (hname,j,v,m)
        for p in result:
            cap = p['cap']
            if cap&v != v: continue
            a = mask(i for i,t in enumerate(perm) if cap>>t&1)
            m = below(change.B[j-1],a)
            if m is not None:
                assert any(t['cap']&m==m for t in prev), (hname,j,v,m)
    return result

def mode(kinds):
    classes = set('truncation' if k.startswith('cap') else
        'open' if k in ('open','axis','open4') else 'bevel' for k in kinds)
    return 'mixed' if len(classes)>1 else next(iter(classes),'fixed')

def extended(cache):
    legacy = cache['blocks']
    by_core = {b['core']:b['id'] for b in legacy[1:]}
    prior = [{} for _ in legacy]
    for name, routes in cache['routes'].items():
        for row in routes: prior[row['id']][name] = row
    basis = json.load(gzip.open(SHIFT/'basis-extended.json.gz'))
    rows = {name:[] for name in cache['routes']}
    tops, blocks = {}, [None]
    for i,b in enumerate(basis,1):
        old = [by_core[c] for c in b['original']]
        assert sum(legacy[j]['types'] for j in old)==b['count']
        families = sorted({name for j in old for name in prior[j]})
        block = dict(id=i,core=i,original=b['original'],legacy=old,kinds=b['kinds'],
            new=b['new'],mode=mode(b['kinds']),gen=sorted(b['gen']),group=b['group'],
            types=b['count'],stats=legacy[old[0]]['stats'])
        blocks.append(block)
        if b['new']:
            h = change.M[b['host']]
            key = h.contract(b['constant'])
            keys = list(on_core(h,b['constant'],b['bits'],key))
            lookup = block['slices'] = slices(b,old,key,keys)
            nh = len(list(rings([t[1] for t in key])))
            block['stats'] = [2+len(key)//2-nh,len(key)//2,nh]
        else:
            j, = old
            assert sorted(change.B[j-1]['gen'])==block['gen']
            assert change.B[j-1]['bits']==b['bits']
            assert change.B[j-1]['constant']==b['constant']
        for name in families:
            members = {j:prior[j][name] for j in old if name in prior[j]}
            pos = (placements(name,members,b,key,keys,lookup) if b['new']
                   else prior[old[0]][name]['pos'])
            rows[name].append(dict(id=i,n=sum(o['n'] for o in members.values()),pos=pos))
            j, at, pp = cache['tops'][name]
            if j in members:
                if b['new']:
                    allwalls = (1<<(len(change.M[name].o)//2))-1
                    at = next(k for k,p in enumerate(pos)
                        if mask(p['base']) | union(mask(e) for e in p['extra'].values()) == allwalls)
                tops[name] = [i,at,pp]
        if i%1000==0: print('Exported',i,'cores',flush=True)
    assert len(blocks)==4959 and len(tops)==141
    assert sorted(j for b in blocks[1:] for j in b['legacy'])==list(range(1,7697))
    assert sum(b['types'] for b in blocks[1:])==53319718
    assert sum(sum(g!=0 for g in b['gen']) for b in blocks[1:])==41544
    print('Rows',sum(map(len,rows.values())),'placements',sum(len(r['pos']) for a in rows.values() for r in a))
    print(Counter(b['mode'] for b in blocks[1:]))
    for o in legacy[1:]:
        for k in ('stats','mode','core'): del o[k]
    write('catalogue',dict(blocks=blocks,legacy=legacy,routes=rows,tops=tops,step=cache['step']))

if __name__=='__main__':
    DATA.mkdir(exist_ok=True,parents=True)
    if '--cached' in sys.argv:
        # Optional input from the earlier 7,696-block edition.
        source=Path(sys.argv[sys.argv.index('--cached') + 1])
        cache=json.loads(zlib.decompress(b64decode(source.read_text().split("'")[1])))
    else:
        r=Routes()
        if '--hosts-only' not in sys.argv:
            # Normalize the integer keys of the route dictionaries as on disk.
            cache=json.loads(json.dumps(legacy_catalogue(r)))
        if '--catalogue-only' not in sys.argv: hosts(r)
    if '--hosts-only' not in sys.argv: extended(cache)
