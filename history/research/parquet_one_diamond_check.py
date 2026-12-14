"""Build and audit the one-diamond parameter dictionary against the CRP register.
Run from CRP with python3.10 research/parquet_one_diamond_check.py.
"""
from pathlib import Path
from parquet_sixty_q27_two_core_audit import expand
from parquet_pass_b_q9_marks import read_marks
from parquet_rim10_search_topology import map_code
from parquet_wheel_catalogue import entry
from parquet_one_diamond_constraints import detect
import parquet_one_diamond as d
from parquet_pass_b_saturated_parents import CoreTopology, remove_caps, unsaturate
from parquet_pass_b_vertex_parents import candidates, clip
from parquet_sixty_q27_contract_maps import contract
from parquet_sixty_trivalent_sweep import fingerprint
from parquet_wheel_explorer_index import permutations,contacts
import csv,json,gzip
from collections import defaultdict,Counter
from itertools import combinations

def complete(code):
    t = CoreTopology(code)
    tips = [s[0] for s in t.stars if len(s) == 5 and all(t.label[d] == 3 for d in s)]
    if not tips:
        return code
    return contract(clip(code, dict(tips=tips,contacts=[])))[0]

def get():
 src='output/parquet-atlas-remainder/'
 r=[x for x in csv.DictReader(open(src+'ordinary-cores.csv')) if 4<=int(x['shape'])<=7]
 a=json.load(gzip.open(src+'templates-and-inverses.json.gz','rt'))
 records=defaultdict(dict)
 for x in r:
  cid=x['core']
  tid,ops=a['from_template_to_core'][cid]
  code=tuple(map(tuple,a['templates'][tid]))
  for step in ops:
   code=unsaturate(code,step['open_pairs'])
   if step['remove_cap_faces']:code,_=remove_caps(CoreTopology(code),step['remove_cap_faces'])
  assert fingerprint(code)==cid
  d=complete(code)
  assert fingerprint(d)==x['direct_fivefold_completion']
  records[d][cid]=x
 return records

def eligible(t):
 stars={s[0]:s for s in t.stars}
 for i in candidates(t,[5]):
  def ok(d):
   star=stars[t.vid[d]]
   return len(star)==3 or t.vid[d] in t.optional
  if all(map(ok,t.faces[i])):yield i

def subsets(a):
 for i in range(len(a)+1):yield from combinations(a,i)

def align(t,names):
    """Fit the nine-face disk by propagating oriented boundary edges."""
    sites=dict(zip(contacts(t),t.optional))
    def v(edge):return sites[tuple(sorted(names[x] for x in edge))]
    vi={0:v('AB'),3:v('BC'),14:v('BD'),7:v('CD'),10:v('AD')}
    fs={i:[(t.vid[p],t.label[p]) for p in f] for i,f in enumerate(t.faces)}
    idx=[]
    orientation=None
    for j,(cycle,word) in enumerate(d.DISK):
        opts=[]
        for i,f in fs.items():
            if i in idx or len(f)!=len(word):continue
            if j<4 and i!=names['ABCD'[j]]:continue
            for flip in ([False,True] if orientation is None else [orientation]):
                r=f[::-1] if flip else f
                for pos in range(len(r)):
                    u=r[pos:]+r[:pos]
                    if [a for x,a in u]!=word:continue
                    if all(vi.get(x,y)==y for x,(y,a) in zip(cycle,u)):
                        opts.append((i,flip,u))
        assert len(opts)==1,(j,names,opts)
        i,orientation,u=opts[0]
        idx.append(i)
        vi.update({x:y for x,(y,a) in zip(cycle,u)})
    assert len(set(vi.values()))==len(vi)==17
    idx.extend(i for i in fs if i not in idx)
    vm={w:k for k,w in vi.items()}
    comp=[]
    for i in idx[len(d.DISK):]:
        f=fs[i][::-1] if orientation else fs[i]
        comp.append(([vm.setdefault(x,len(vm)) for x,a in f],[a for x,a in f]))
    assert len(t.stars)==len(vm)
    return idx,vm,comp


def encode(T,rr,info):
    t=CoreTopology(T)
    uid=fingerprint(T)
    positions=info[uid]
    names=dict(positions['labels'])
    shape=int(next(iter(rr.values()))['shape'])
    adj=defaultdict(set)
    for a,b in contacts(t):
        adj[a].add(b)
        adj[b].add(a)
    if shape==5:names.update(zip('EF',sorted(set(adj)-set(names.values()))))
    for x,y in zip('AC','EF'):
        if shape in (6,7) and len(adj[names[x]])==3:
            names[y],=adj[names[x]]-set(names.values())
    el=list(eligible(t))
    names.update(zip('UV',sorted(set(el)-set(adj))))
    indices,vm,comp=align(t,names)
    letters=''.join(names)
    inv={v:k for k,v in names.items()}
    spell=lambda vs:''.join(sorted(inv[i] for i in vs))
    assert sorted(spell(e) for e in contacts(t))==d.EDGES[shape].split()
    sym=sorted(''.join(inv[g[i]] for i in names.values()) for g in permutations(t))
    assert len(set(sym))==len(sym)
    assert len(set(r['template'] for r in rr.values()))==1
    xy=[None]*len(vm)
    for v,i in vm.items():xy[i]=[round(z,6) for z in positions['xy'][str(v)]]
    f=dict(shape=shape,template_id=next(iter(rr.values()))['template'],form_id=uid,
           letters=letters,faces=[indices.index(i) for i in names.values()],symmetries=sym,
           eligible=spell(el),conditions={},complement=comp,outer=indices.index(positions['outer']),xy=xy)
    assert map_code(d.DISK+comp,None)==T
    return f

def label_edges(f,s,core):
    from parquet_pass_b_saturated_parents import raw_map,dart_alignment
    t=CoreTopology(core)
    faces=d.face_map(f,s,())
    raw,_=raw_map(faces)
    a=CoreTopology(raw)
    align,_=dart_alignment(raw,core)
    active=dict(zip(f['faces'],f['letters']))
    ids=[i for i in range(len(d.DISK+f['complement'])) if active.get(i) not in s]
    rename={t.fid[align[g[0]]]:active.get(ids[i]) for i,g in enumerate(a.faces)}
    labels=[''.join(sorted(rename[x] for x in pair)) for pair in contacts(t)]
    assert sorted(labels)==d.available(f,s)
    return labels


def finish(f,T,rr,seen,stats):
    sel=[]
    for s in d.subsets(f['eligible']):
        orbit={d.image(s,g) for g in d.group(f)}
        if s!=min(orbit):continue
        c=map_code(d.face_map(f,s,()),None)
        assert complete(c)==T
        uid=fingerprint(c)
        stats['all']+=1
        if uid not in rr:
            n=len(entry(c)['masks'])
            stats['exception' if n else 'impossible']+=1
            assert (n>0)==(uid not in rr and len(rr)==1 and len(f['eligible'])>=4)
            continue
        assert uid not in seen
        seen[uid]=(rr[uid],s,f['form'])
        sel.extend(orbit)
        t=CoreTopology(c)
        edges=label_edges(f,s,c)
        induced={tuple(edges.index(d.image([e],g)[0]) for e in edges)
                 for g in d.group(f) if d.image(s,g)==s}
        rec=entry(c)
        assert induced==set(map(tuple,rec['group']))
        assert len(rec['masks'])==int(rr[uid]['types'])
        test=detect(t)
        rule=[]
        if test:
            pick=lambda a:sorted(e for i,e in enumerate(edges) if (1<<i)&test[a])
            rule=[test['kind'],pick('L'),pick('R')]
            f['conditions'][''.join(s)]=rule
        for m in range(1<<len(edges)):
            o=[e for i,e in enumerate(edges) if (1<<i)&m]
            assert d.allowed(rule,o)==(all(m&b for b in rec['positive']) and
                all(bool(m&a)==bool(m&b) for a,b in rec['pairs']))
    assert len(sel)==len(set(sel))
    f['maximal']=sorted(''.join(s) for s in sel if not any(set(s)<set(z) for z in sel))
    f['full_only']=() not in sel
    if f['full_only']:assert sel==[tuple(f['eligible'])]
    assert sorted(set(u for s in d.tips(f) for u in [d.image(s,g) for g in d.group(f)]))==sorted(sel)


def check(data,seen):
    full=set()
    recorded=Counter()
    passes=Counter()
    sectors=defaultdict(Counter)
    with gzip.open('output/parquet-construction-roots.json.gz','rt') as source:
        later={k:v for k,v in json.load(source)['types'].items() if v['core'] in seen}
    original={}
    counts=Counter()
    for i,f,s,o in d.catalogue(data):
        fs=d.face_map(f,s,o)
        code=map_code(fs,None)
        assert code not in full
        full.add(code)
        core,n=contract(code)
        assert n==len(o)
        uid=fingerprint(core)
        row,ss,j=seen[uid]
        assert j==f['form'] and s==ss
        counts[uid]+=1
        h=fingerprint(code)
        recorded[h]=(uid,n)
        if uid not in original:
            t=CoreTopology(core)
            rec=entry(core)
            original[uid]={map_code(expand(t,{v for i,v in enumerate(rec['sites']) if m>>i&1}),None)
                           for m in rec['masks']}
        original[uid].remove(code)
        q,marks,mixed=read_marks(code)
        if mixed:
            assert h not in later
            sector='B'
        else:
            mark=later.pop(h)
            assert (mark['core'],mark['opened_sites'])==(uid,n)
            sector=mark['sector']
        sectors[uid][sector]+=1
        passes[sector]+=1
    assert len(full)==len(recorded)==4185
    assert counts=={uid:int(r['types']) for uid,(r,_,_) in seen.items()}
    assert not later and not any(original.values())
    for uid,(row,_,_) in seen.items():
        assert all(sectors[uid][p]==int(row[p]) for p in list(row)[list(row).index('B'):])
    print('Pass audit',dict(passes))
    print('Unique full maps',len(full),'on',len(seen),'cores')


def build():
    records=get()
    # Retain just the orientation and drawing of each direct completion.
    # Recompute its entire map, tip rules, and opening restrictions.
    info={}
    lookup={fingerprint(q):q for q in records}
    for old in d.forms():
        t=CoreTopology(lookup[old['form_id']])
        idx,vm,_=align(t,old['anchors'])
        info[old['form_id']]=dict(labels=old['anchors'],outer=idx[old['outer']],
            xy={str(v):old['xy'][j] for v,j in vm.items()})
    raw=[]
    for T,rr in records.items():
        f=encode(T,rr,info)
        f['anchors']=info[f['form_id']]['labels']
        raw.append((f,T,rr))
    def sortkey(item):
        f,T,rr=item
        return (f['shape'],f['template_id'],len(T),f['form_id'])
    seen={}
    ids={}
    data=[]
    stats=Counter()
    for i,(f,T,rr) in enumerate(sorted(raw,key=sortkey),1):
        f['template']=ids.setdefault(f['template_id'],len(ids)+1)
        f['form']=i
        finish(f,T,rr,seen,stats)
        data.append(f)
    assert len(seen)==446 and len(ids)==74 and len(data)==83
    print(stats)
    print('Tip rules',Counter('full' if f['full_only'] else 'all' if f['maximal']==[f['eligible']] else 'partial' for f in data))
    check(data,seen)
    assert json.loads(json.dumps(data))==d.forms()
    d.burnside(data)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    build()
