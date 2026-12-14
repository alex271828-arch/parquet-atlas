"""Read-only re-audit of all 56,142 entries of the final eight Atlas families.

Run python3.10 research/parquet_final_small_audit.py from CRP. The site supplies
only the construction choices and the face cycles used by its viewer. Recompute
all canonical IDs including reflection, contract ordinary openings (the library
also checks full inverse expansion), classify B marks, and compare with census
sources. Separately reconstruct the maps from saturated templates, inverse
instructions and intrinsic opening constraints modulo full core automorphisms.
Regenerate the early prisms and slabs from their construction programs.
Output tmp/final-small.json.
"""
import csv, gzip, json, subprocess, multiprocessing, hashlib
from collections import Counter, defaultdict
from pathlib import Path
from parquet_rim10_search_topology import map_code
from parquet_sixty_trivalent_sweep import fingerprint
from parquet_sixty_q27_contract_maps import contract
from parquet_pass_b_q9_marks import menus,read_marks

OUT=Path(__file__).resolve().parents[1]/'output'
APP=OUT/'dodecahedral-explorer/dist'
SRC=OUT/'parquet-atlas-remainder'
TMP=OUT.parent/'tmp'
SCRIPT=r"""
const fs=require('fs'),assert=require('assert').strict;
const read=s=>fs.readFileSync(s+'.js','utf8');
const emit=(...a)=>process.stdout.write(JSON.stringify(a)+'\n');
for (const [file,name] of [['wheel','wheels'],['diamond','diamonds'],['one','one'],['paths','paths'],['triangles','triangles']]){
 const W=new Function(read(file+'-data')+'\n'+read('wheel-index')+'\nreturn Wheels')();
 let n=0;
 for(const t of W.templates){
    const data=JSON.parse(fs.readFileSync(name+'/'+t.number+'.json','utf8'));
    assert.equal(data.length,t.cores.length);
    for(const s of W.types.slice(t.first,t.first+t.size)){
        assert.equal(s.n,++n);
        const m=W.mesh(s,data),g=data[s.c.index];
        assert.equal(g.info.length,s.c.masks.length);
        const [uid,pass]=g.info[s.idx];
        const shape=t.shape??(name==='diamonds'?3:t.edges.length===10?1:2);
        emit(name,n,uid,pass,g.id,t.template_id??t.id,shape,m.opened.length,m.faces.map(f=>[f.v,f.angles]));
    }
 }
 assert.equal(W.types.length,n+1);
}
const N=new Function(read('no-contacts-data')+'\nreturn NoContactsData')();
for(const [i,t] of N.types.entries()) emit('no-contacts',i+1,t.id,t.pass,t.id,N.templates[t.t-1],23,0,t.f);
const C=new Function(read('cycles-data')+'\nreturn CycleData')();
for(const [i,t] of C.types.entries()) emit('cycles',i+1,t.id,t.sector,t.id,C.templates[t.template-1].id,t.shape,0,t.faces.map((v,j)=>[v,t.angles[j]]));
const P=new Function(read('prisms-data')+'\nreturn PrismData')();
for(const [i,t] of P.types.entries()) emit('prisms',i+1,t.id,t.seed,null,null,t.kind,0,t.faces.map((v,j)=>[v,t.angles[j]]));
"""

def check(line):
    family,n,uid,sector,cid,tid,shape,opened,faces=json.loads(line)
    code=map_code(faces,None)
    assert fingerprint(code)==uid,(family,n,uid)
    if family=='prisms':return family,n,uid,sector,cid,tid,shape,opened,None,None,False,False
    core,k=contract(code)
    assert k==opened and fingerprint(core)==cid,(family,n,uid,cid)
    q,d,num=read_marks(code)
    assert (sector=='B')==bool(num),(family,n,sector,num)
    owner=incidence=None
    tri=other=False
    if num:
        b9,b27=bool(q&1<<8),bool(q&1<<26)
        tri=bool(d&1<<menus()[1]['33333'])
        assert not q&1<<24
        other=bool(q&~((1<<8)|(1<<26)))
        if b27:
            owner='Q27'
            incidence='Q27'+('+T' if tri else '')+('+Q9' if b9 else '')+('+small' if other else '')
        elif b9:owner='Q9_outside_Q27'
        elif tri:owner='finite_T_outside_Q27_Q9'
        elif other:owner='remaining_single'
        else:owner='remaining_higher'
    return family,n,uid,sector,cid,tid,shape,opened,owner,incidence,tri,other and not b9 and not b27

def digest(items):
    return hashlib.sha256(''.join(k+'\n' for k in sorted(items)).encode('ascii')).hexdigest()

def read(name):
    return json.loads((OUT/'parquet-pass-b-union'/(name+'.json')).read_text())

from parquet_wheel_catalogue import entry, CoreTopology, remove_caps, unsaturate, expand

def inverse(arg):
    cid,tid,ops,base,n=arg
    code=tuple(map(tuple,base))
    assert fingerprint(code)==tid
    for op in ops:
        code=unsaturate(code,op['open_pairs'])
        if op['remove_cap_faces']:
            code,_=remove_caps(CoreTopology(code),op['remove_cap_faces'])
    assert fingerprint(code)==cid
    core=CoreTopology(code)
    if not core.optional:
        assert n==1
        return {cid}
    rec=entry(code)
    assert len(rec['masks'])==n,(cid,len(rec['masks']),n)
    ids={fingerprint(map_code(expand(core,{v for i,v in enumerate(rec['sites']) if m&(1<<i)}),None)) for m in rec['masks']}
    assert len(ids)==n
    return ids

def replay(rows):
    with gzip.open(SRC/'templates-and-inverses.json.gz','rt') as fp:
        archive=json.load(fp)
    params=[(cid,tid,ops,archive['templates'][tid],int(rows[cid]['types']))
             for cid,(tid,ops) in archive['from_template_to_core'].items()]
    assert len(params)==len(rows)
    assert all(tid==rows[cid]["template"] for cid,tid,*_ in params)
    ids=set()
    with multiprocessing.Pool(4) as pool:
        for j,group in enumerate(pool.imap_unordered(inverse,params,chunksize=8),1):
            assert ids.isdisjoint(group)
            ids.update(group)
            if j%500==0:print(j,len(ids),flush=True)
    return ids

def audit():
    rows={r['core']:r for r in csv.DictReader((SRC/'ordinary-cores.csv').open())}
    early={r['pass']:r for r in csv.DictReader((SRC/'early-passes.csv').open())}
    with gzip.open(OUT/'parquet-construction-roots.json.gz','rt') as fp:
        later={u:d for u,d in json.load(fp)['types'].items() if d['core'] in rows}
    sector_list=list(rows[next(iter(rows))])[11:]
    owners,incidences,counts=defaultdict(Counter),defaultdict(Counter),defaultdict(Counter)
    fibers=read('ordinary-core-union')['fibers']
    trivalent=read('trivalent-q25')['finite_trivalent_core_ids']
    single={r['id'] for r in read('single-finite')['rows_outside_large']}
    q27=read('q27-marks')['cores']
    seen=set()
    family_ids=defaultdict(set)
    family_cores=defaultdict(set)
    family_templates=defaultdict(set)
    family_sectors=defaultdict(Counter)
    early_counts=defaultdict(Counter)
    shapes=Counter()
    p=subprocess.Popen(['node','-e',SCRIPT],cwd=APP,stdout=subprocess.PIPE)
    with multiprocessing.Pool(4) as pool:
      for i,result in enumerate(pool.imap(check,p.stdout, chunksize=128),1):
        family,n,uid,sector,cid,tid,shape,k,owner,incidence,tri,small=result
        assert n==len(family_ids[family])+1 and uid not in seen
        seen.add(uid)
        family_ids[family].add(uid)
        family_sectors[family][sector]+=1
        if i%5000==0:print(i,family,n,flush=True)
        if family=='prisms':
            early_counts[sector][shape]+=1
            continue
        family_cores[family].add(cid)
        family_templates[family].add(tid)
        row=rows[cid]
        assert row['template']==tid and int(row['shape'])==shape,(family,n,tid,row)
        counts[cid][sector]+=1
        shapes[shape]+=1
        if sector=='B':
            assert uid not in later and cid in fibers
            assert tri==(trivalent.get(uid)==cid)
            assert small==(uid in single)
            owners[cid][owner]+=1
            if incidence:incidences[cid][incidence]+=1
        else:
            r=later.pop(uid)
            assert (r['core'],r['sector'],r['opened_sites'])==(cid,sector,k)
    assert p.wait()==0
    assert not later and len(seen)==56142 and counts.keys()==rows.keys() and len(rows)==4166
    for cid,r in rows.items():
        assert int(r['types'])==counts[cid].total()
        assert all(counts[cid][s]==int(r[s]) for s in sector_list)
        assert owners[cid]==fibers.get(cid,{}).get('disjoint_counts',{}),(cid,owners[cid],fibers.get(cid,{}))
        assert incidences[cid]==q27.get(cid,{}).get('incidence',{}),(cid,incidences[cid],q27.get(cid,{}))
    assert len(early_counts)==16
    for sector,r in early.items():
        assert int(r['types'])==early_counts[sector].total()
        for k,label in enumerate(('Bare right prism','Attachments on prism walls','Triangular and trapezoidal slabs')):
            assert early_counts[sector][k]==int(r[label])
    assert shapes=={int(r['shape']):int(r['types']) for r in csv.DictReader((SRC/'contact-shapes.csv').open())}
    assert sum(map(len,family_templates.values()))==len(set.union(*family_templates.values()))==1024
    assert sum(map(len,family_cores.values()))==len(rows)
    rebuilt=replay(rows)
    assert rebuilt==seen-family_ids['prisms']
    from parquet_prisms_explorer_index import build
    early_files=build()
    assert all((APP/f).read_text()==s for f,s in early_files.items())
    regenerated_early={r['type_id'] for r in csv.DictReader(early_files['prisms.csv'].splitlines())}
    assert regenerated_early==family_ids['prisms']
    assert rebuilt|regenerated_early==seen
    output=dict(regenerated_ordinary_maps=len(rebuilt),regenerated_ordinary_sorted_id_lines_sha256=digest(rebuilt),
        regenerated_early_maps=len(regenerated_early),missing=0,extra=0,duplicates=0,
        distinct=len(seen),sorted_id_lines_sha256=digest(seen),ordinary_cores=len(rows),
        saturated_templates=1024,pass_B=sum(c.total() for c in owners.values()),
        after_B=sum(c.total()-c['B'] for c in counts.values()),early=sum(c.total() for c in early_counts.values()),
        B_owners=sum(owners.values(),Counter()),shapes=shapes,
        families={f:dict(types=len(ids),sorted_id_lines_sha256=digest(ids),passes=family_sectors[f],
          cores=len(family_cores[f]),templates=len(family_templates[f])) for f,ids in family_ids.items()})
    TMP.mkdir(exist_ok=True)
    (TMP/'final-small.json').write_text(json.dumps(output,indent=2)+'\n')
    print({k:v for k,v in output.items() if k!='families'})

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable Python assertions')
    audit()
