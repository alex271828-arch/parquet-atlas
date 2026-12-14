"""Build wheel data for the Parquet Atlas from the reversible remainder classification."""
import gzip, json, csv, math, sys
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from parquet_f_cap_witnesses import oriented_faces
from parquet_pass_b_saturated_parents import CoreTopology, clipped_faces, raw_map, dart_alignment, fingerprint
from parquet_wheel_catalogue import load_cores
OUT=Path('output/parquet-atlas-remainder')
DEST=Path('output/dodecahedral-explorer/dist')

def identify(t, c, template):
    """Carry original face ids to the saturated template. Each extra face represents a tip."""
    tips=[s[0] for s in t.stars if len(s) in (3,4,5) and all(t.label[d]==3 for d in s)]
    if c==template:
        assert not tips
        return list(range(len(t.faces))),[]
    raw,_=raw_map(oriented_faces(clipped_faces(c,dict(tips=tips,contacts=[]))))
    a=CoreTopology(raw)
    want={d for s in a.stars if len(s)==3 and sum(a.label[d]==6 for d in s)==2
          for d in s if a.label[d]==a.label[a.follow[a.twin[d]]]==6}
    drop={d for d in want if a.twin[d] in want}
    keep=[d for d in a.fid if d not in drop]
    ind={d:i for i,d in enumerate(keep)}
    merged={a.follow[d] for d in drop}
    u=[(3 if d in merged else a.label[d],
          ind[a.follow[a.follow[d]] if a.follow[d] in drop else a.follow[d]],ind[a.twin[d]]) for d in keep]
    align,_=dart_alignment(u,template)
    target=CoreTopology(template)
    faces=[target.fid[align[ind[next(d for d in f if d in ind)]]] for f in a.faces]
    assert sorted(faces)==list(range(len(target.faces)))
    return faces,tips

def contacts(t):
    return [tuple(sorted([a[1],b[1]])) for a,b in t.optional.values()]

def permutations(t):
    for flip in (False,True):
        s,o=(t.prev,[t.follow[t.twin[t.prev[d]]] for d in range(len(t.fid))]) if flip else (t.follow,t.twin)
        for root in t.fid:
            if t.label[root]!=t.label[0]:continue
            m={0:root}; queue=[0]
            for d in queue:
                if t.label[d]!=t.label[m[d]]: break
                for x,y in ((t.follow[d],s[m[d]]),(t.twin[d],o[m[d]])):
                    if x in m:
                        if m[x]!=y:break
                    else:
                        m[x]=y; queue.append(x)
                else:continue
                break
            else:
                assert len(m)==len(t.fid)
                yield [t.fid[m[f[0]]] for f in t.faces]

def load():
    a=json.load(gzip.open(OUT/'templates-and-inverses.json.gz','rt'))
    data={}
    for row,c in load_cores():
        cid,tid=row['core'],row['template']
        tmpl=tuple(map(tuple,a['templates'][tid]))
        assert fingerprint(c)==cid
        if tid not in data:
            t=CoreTopology(tmpl)
            data[tid]=dict(t=t,tid=tid,extended=(row['shape']=='2'),perms=list(permutations(t)),cores=[],code=tmpl)
        x=data[tid]; t=x['t']
        k=CoreTopology(c)
        faces,tips=identify(k,c,tmpl)
        labels=faces[len(k.faces):]
        ct=[tuple(sorted((faces[i],faces[j]))) for i,j in contacts(k)]
        assert sorted(ct)==sorted(p for p in contacts(t) if not set(p).intersection(labels)), (tid,cid,ct,contacts(t),labels)
        x['cores'].append(dict(cid=cid,count=int(row['types']),k=k,faces=faces,tips=tips,caps=labels,ct=ct))
    return data

def report(data):
    counts=Counter()
    for tid,x in data.items():
        t=x['t']; graph=contacts(t)
        assert len(set(graph))==len(graph)
        wheel=set(sum(graph,()))
        seen=set()
        for core in x['cores']:
            caps=core['caps']
            counts[tuple(sorted(len(t.faces[i]) for i in caps))]+=1
            for i in caps:
                if i not in wheel: print('extra',tid[:6],i,len(t.faces[i]),caps,core['count'])
            key=min(tuple(sorted(g[i] for i in caps)) for g in x['perms'])
            assert key not in seen,(tid,core['cid'],key)
            seen.add(key)
        print(tid[:6],len(t.faces),len(x['perms']),len(seen),Counter(i for e in graph for i in e))
    print(counts)
if __name__=='__main__' and 'report' in sys.argv: report(load())

from parquet_wheel_templates import layout

def mask(s):
    return sum(1<<i for i in s)

def pretty(c):
    return c.bit_count(),c

def prepare(x,cat):
    t=x['t']
    pts,outer=layout(x['code'])
    vi={v:i for i,v in enumerate(pts)}
    hub,=[i for i,n in Counter(sum(contacts(t),())).items() if n==5]
    rim=[next(i for v,i in t.optional[t.vid[d]] if i!=hub) for d in t.faces[hub]]
    nodes=[hub]+rim+sorted(set(sum(contacts(t),()))-{hub,*rim})
    extra=set(f for c in x['cores'] for f in c['caps'])-set(nodes)
    assert len(extra)<=1 and outer not in nodes+list(extra)
    nodes+=sorted(extra)
    edges=[(0,i) for i in range(1,6)]+[(i,i%5+1) for i in range(1,6)]
    pairs={tuple(sorted([nodes.index(i),nodes.index(j)])):vi[v] for (i,j),v in zip(contacts(t),t.optional)}
    if x['extended']: edges+=sorted(p for p in pairs if 6 in p)
    points=[pairs[tuple(sorted(e))] for e in edges]
    assert len(points)==len(pairs)
    perms=x['perms']
    pn=[[nodes.index(g[v]) for v in nodes] for g in perms]
    ep={tuple(sorted(e)):i for i,e in enumerate(edges)}
    pe=[[ep[tuple(sorted((g[i],g[j])))] for i,j in edges] for g in pn]
    assert len(set(map(tuple,pn)))==len(pn)
    records=[]
    for c in x['cores']:
        k=c['k']
        r=cat[c['cid']]
        assert r['sites']==list(k.optional)
        tips=[nodes.index(v) for v in c['caps']]
        place=min(range(len(pn)),key=lambda i: mask(pn[i][v] for v in tips))
        base=perms[place]
        tm=mask(pn[place][v] for v in tips)
        sites=[ep[tuple(sorted(nodes.index(base[v]) for v in pair))] for pair in c['ct']]
        def transport(m):
            return mask(j for i,j in enumerate(sites) if m>>i&1)
        stab=[e for p,e in zip(pn,pe) if mask(p[i] for i in range(len(nodes)) if tm>>i&1)==tm]
        group={tuple(sites.index(g[i]) for i in sites) for g in stab}
        assert set(map(tuple,r['group']))==group
        def rep(raw):
            return min(mask(g[j] for i,j in enumerate(sites) if raw>>i&1) for g in stab)
        order=sorted(range(c['count']),key=lambda i:pretty(rep(r['masks'][i])))
        assert len(set(map(rep,r['masks'])))==c['count']
        c.update(order=order,base=base,sites=sites,tm=tm)
        records.append(dict(tips=tm,masks=[transport(r['masks'][i]) for i in order],
            positive=list(map(transport,r['positive'])),pairs=[[transport(a),transport(b)] for a,b in r['pairs']]))
    order=sorted(range(len(records)),key=lambda j:pretty(records[j]['tips']))
    x['cores']=[x['cores'][j] for j in order]
    return dict(id=x['tid'],nodes=nodes,labels='HABCDE'+('F' if x['extended'] else 'Q' if extra else ''),
        edges=edges,points=points,group=perms,outer=outer,xy=[[round(float(v)*600,2) for v in p] for p in pts.values()],
        faces=[[[vi[t.vid[d]] for d in f],[t.label[d] for d in f]] for f in t.faces],
        cores=[records[j] for j in order])

def catalog():
    cat=json.load(open('tmp/wcat.json'))
    data=sorted(load().values(),key=lambda x:(x['extended'],len(x['t'].faces),sorted(len(f) for f in x['t'].faces),x['tid']))
    idx=[prepare(x,cat) for x in data]
    print([(i+1,d['labels'],len(d['faces']),d['outer'],len(d['cores']),len(d['cores'][0]['masks'])) for i,d in enumerate(idx) if i<5 or len(d['nodes'])>6])
    (DEST/'wheel-data.js').write_text('const WheelData = '+json.dumps(idx,separators=(',',':'))+';\n')
    return data,idx,cat
if __name__=='__main__' and 'index' in sys.argv: catalog()

from scipy.linalg import qr

def geometry(c,t,rec,ids):
    k=c['k']
    def vid(p):return k.points.index(p)
    faces=[]
    for i,f in enumerate(k.faces):
        v=[]; w=[]
        for d in f:
            a=vid(k.origin[k.twin[k.prev[d]]]); b=vid(k.origin[d])
            if a!=b:
                assert k.label[d]==3
                v.extend([a,b]); w.extend([6,6])
            else:
                v.append(b); w.append(k.label[d])
        faces.append([c['base'][c['faces'][i]],v,w])
    tips=[[c['base'][f],vid((v,-1))] for f,v in zip(c['caps'],c['tips'])]
    sites=[[j,vid(a),vid(b)] for j,(a,b) in zip(c['sites'],k.optional.values())]
    ids={m:[uid,p] for m,uid,p in ids}
    order=c['order']
    info=[ids[rec['masks'][i]] for i in order]
    xyz=np.asarray(rec['xyz'])[order]
    m=xyz.reshape(len(order),-1)
    # Store actual members as a basis, with coefficients for the remaining ones.
    q,r,piv=qr(m.T,pivoting=True,mode='economic')
    rank=int(sum(abs(r.diagonal())>1.e-7))
    coef=[]
    basis=m
    if rank*sum(m.shape)<m.size:
        basis=m[piv[:rank]]
        coef=np.round(np.linalg.lstsq(basis.T,m.T,rcond=None)[0].T,11)
        assert np.max(np.abs(coef@basis-m))<2.e-8
        coef=coef.tolist()
    return dict(id=c['cid'],sites=sites,faces=faces,tips=tips,basis=basis.tolist(),weights=coef,info=info)

def build():
    data,index,cat=catalog()
    metrics=json.load(open('tmp/wreal.json'))
    audit=json.load(gzip.open('tmp/wcat_maps.json.gz'))
    out=DEST/'wheels'
    out.mkdir(exist_ok=True)
    for i,(x,t) in enumerate(zip(data,index),1):
        gs=[]
        for c in x['cores']:
            key=c['cid']
            assert metrics[key]['masks']==cat[key]['masks']
            gs.append(geometry(c,t,metrics[key],audit[key]))
        (out/f'{i}.json').write_text(json.dumps(gs,separators=(',',':'),allow_nan=False))
    print(len(data),'templates exported')

if __name__=='__main__' and len(sys.argv)==1:build()
