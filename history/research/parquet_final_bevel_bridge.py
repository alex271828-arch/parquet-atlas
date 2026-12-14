"""Audit both beveled Atlas families against the census.

From CRP run python3.10 research/parquet_final_bevel_bridge.py. Every address
is tested for a B face from its opening mask. Render the first and last on
each core and all non-B cases, canonicalize, contract, and compare with the
assigned core and archived later map IDs. No site or census files are written.
"""
import csv
from collections import Counter, defaultdict
import json
from subprocess import Popen, PIPE

from parquet_final_bridge import ROOT, OUT, DIST, read, map_code, contract, fingerprint
from parquet_pass_b_q9_marks import read_marks

VIEWER = r"""
const fs=require('node:fs'), assert=require('node:assert/strict');
const names='rot-data rot-index rot-geometry ico-data ico-geometry br-data br-index br-geometry bi-data bi-index bi-geometry';
const [R,B,BG,I,IG]=new Function(names.split(' ').map(n=>fs.readFileSync(n+'.js','utf8')).join('\n;\n')+
    '\nreturn [RotIndex,BrIndex,BrGeometry,BiIndex,BiGeometry]')();
function pop(m){let n=0;for(;m;m&=m-1) ++n;return n;}
function processCore(c,index,family) {
  const br=family===4, G=br?BG:IG, first=br?c.start:c.first, count=br?c.total:c.types;
  const available=br?c.available:I.maskOf(c.contacts), uid=br?c.uid:c.core;
  const lookup=n=>{
    const r=br?B.type(n):I.lookup(n);
    assert.equal(br?r.core:r.ref,c);
    return r.mask;
  };
  const mask0=lookup(first), mesh=G.build(c,mask0), full=G.surface(c,available);
  assert.equal(full.faces.length,mesh.faces.length);
  assert.equal(full.opened.length,pop(available));
  // A B face has labels 3,6,6,6,6 in cyclic order. On a triangular
  // remnant, closing a site replaces adjacent 6,6 by 3. Each face has
  // 6-|face| labels 3. Record the bit set of sites incident to it.
  const rules=[];
  for (const [i,f] of full.faces.entries()) {
    const g=mesh.faces[i];
    if(!g.angles.every(a=>a===3||a===6))continue;
    const sites=full.opened.reduce((m,e)=>e.v.every(x=>f.v.includes(x))?m|(1<<e.site):m,0);
    assert.equal(g.v.length,f.v.length-pop(sites&~mask0));
    assert.equal(g.angles.filter(a=>a===3).length,6-g.v.length);
    if(f.v.length>=5)rules.push([sites,f.v.length-5]);
  }
  const samples=[];
  let b=0;
  for(let k=0;k<count;k++){
    const mask=lookup(first+k);
    const isB=rules.some(([sites,closed])=>pop(sites&~mask)===closed);
    if(isB)b++;
    if(k===0||k===count-1||!isB){
      const body=k===0?mesh:G.build(c,mask);
      const observed=body.faces.some(f=>f.angles.slice().sort().join('')==='36666');
      assert.equal(observed,isB);
      assert.equal(body.opened.reduce((m,e)=>m|(1<<e.site),0),mask);
      samples.push({mask,isB,n:first+k,faces:body.faces.map(f=>[f.v,f.angles])});
    }
  }
  const row={family,index,first,count,uid,b,bevels:c.bevels,samples};
  if(br)row.parentIndex=c.parent;
  else Object.assign(row,{parent:c.parent,cut:c.cut,sector:c.sector,pass_B:c.pass_B});
  process.stdout.write(JSON.stringify(row)+'\n');
}
B.cores.forEach((c,i)=>processCore(c,i,4));
I.cores.forEach((c,i)=>processCore(c,i,5));
"""

def audit():
    fibers=read('parquet-pass-b-union/ordinary-core-union.json')['fibers']
    codes=read('parquet-pass-b-union/residual-core-codes.json.gz')
    later=read('parquet-construction-roots.json.gz')['types']
    extra=defaultdict(Counter)
    for datum in later.values():
        extra[datum['core']][datum['sector']]+=1
    with (OUT/'parquet-remaining-cores.csv').open() as fp:
        register={r['core']:r for r in csv.DictReader(fp)}
    cuts={r['core']:r for r in read('parquet-beveled-icosahedral-cuts.json')['cores']}
    expected={4:{cid for cid,r in register.items() if r['construction']=='paired_rotundas'},5:set(cuts)}
    assert {cid for cid,r in register.items() if r['construction']=='icosahedron'}=={cid for cid in cuts if cid in fibers}
    prior=ROOT/'tmp/final-bridge.json'
    parents={}
    if prior.is_file():
        parents={(r['family'],r['index']):r['id'] for r in json.loads(prior.read_text())['cores']}
    seen=set()
    observed=set()
    stats={f:Counter() for f in (4,5)}
    rows=[]
    command=Popen(['node','-e',VIEWER],cwd=DIST,stdout=PIPE)
    for raw in command.stdout:
        row=json.loads(raw)
        f,uid,b=row['family'],row['uid'],row['b']
        tally=stats[f]
        assert row['index']==tally['cores'] and row['first']==tally['count']+1
        assert uid in expected[f] and uid not in seen
        seen.add(uid)
        assert b==fibers.get(uid,{}).get('types',0),(row['index'],uid,b,fibers.get(uid))
        assert row['count']==b+extra[uid].total()
        if b:
            reg=register[uid]
            assert (b,row['count'],len(row['bevels']))==tuple(int(reg[k]) for k in ('pass_B','types','matching_size'))
            assert sum(fibers[uid]['disjoint_counts'].values())==b
            tally['pass_B_cores']+=1
        if f==4:
            row['parent']=register[uid]['parent']
            if parents:assert parents[2,row['parentIndex']]==row['parent']
        else:
            r=cuts[uid]
            assert all(row[k]==r[k] for k in ('cut','bevels','parent','sector','pass_B'))
            assert row['pass_B']==b
            if parents:assert row['parent'] in {p for (x,_),p in parents.items() if x==3}
        samples=row['samples']
        assert samples[0]['n']==row['first'] and samples[-1]['n']==row['first']+row['count']-1
        check_later=Counter()
        for sample in samples:
            body=map_code(sample.pop('faces'),None)
            core,k=contract(body)
            assert fingerprint(core)==uid and k==sample['mask'].bit_count()
            if b:assert tuple(map(tuple,codes[uid]))==core
            key=fingerprint(body)
            assert key not in observed
            observed.add(key)
            assert bool(read_marks(body)[2])==sample['isB']==(key not in later)
            if not sample['isB']:
                datum=later[key]
                assert datum['core']==uid and datum['opened_sites']==k
                check_later[datum['sector']]+=1
                sample['sector']=datum['sector']
            sample['id']=key
        assert check_later==extra[uid]
        row['later']=dict(check_later)
        tally.update(cores=1,count=row['count'],B=b,samples=len(samples),endpoints=min(2,row['count']),
                     later_samples=check_later.total())
        tally.update(check_later)
        rows.append(row)
    assert command.wait()==0
    assert seen==expected[4]|expected[5] and len(seen)==2295
    assert {uid for uid,r in later.items() if r['core'] in seen}==observed.intersection(later)
    for f,total in [(4,1361433),(5,1094453)]:
        assert stats[f]['count']==total
        print(f,stats[f])
    return dict(summary=stats,checked_parent_crosswalk=bool(parents),cores=rows)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable Python assertions')
    result=audit()
    dest=ROOT/'tmp'/'final-bevel-bridge.json'
    dest.parent.mkdir(exist_ok=True)
    dest.write_text(json.dumps(result,indent=2)+'\n')
