// node research/parquet_final_large_audit.js
// Traverse the shipped indexes in their natural bucket order, forcing a
// forward and inverse lookup for every nontrivial opening or bevel choice.
// Additional cross-checks run separately from the repository root:
//   python3.10 research/parquet_dodecahedral_burnside.py
//   python3.10 research/parquet_rotunda_burnside.py
//   python3.10 research/parquet_icosahedron_midpoint.py --json tmp/final-large-ico-burnside.json
//   cmp tmp/final-large-ico-burnside.json output/parquet-icosahedron-midpoint.json
//   for name in rotunda icosahedron beveled_rotunda beveled_icosahedron
//   do node "research/parquet_${name}_explorer_check.js" || exit 1
//   done
// Subtotal keys in family order are (modified centers, seats), (join,
// restored poles), cuts, (bevels, restored poles), (bevels, cuts).
'use strict';
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
const {Worker,isMainThread,parentPort,workerData}=require('node:worker_threads');
const root=path.resolve(__dirname,'..'),dist=path.join(root,'output/dodecahedral-explorer/dist');
const read=file=>fs.readFileSync(path.join(dist,file+'.js'),'utf8');
const load=(names,out)=>new Function(names.split(' ').map(read).join('\n;\n')+'\n;return '+out)();
const T=[22965305,17463561,10378824,1361433,1094453];
const names=['Dodecahedra','Paired rotundas','Icosahedral cuts','Beveled rotundas','Beveled cuts'];
const sum=a=>a.reduce((s,x)=>s+x,0);
const popcount=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const add=(obj,k,v)=>obj[k]=(obj[k]||0)+v;
function check(i){
  const result={name:names[i],placements:0,blocks:0,types:0,roundTrips:0,singletons:0,subtotals:{}};
  const start=performance.now();
  if(i===0){
    load('host atlas-data atlas','null');
    // Independent regeneration of all placement representatives and
    // stabilizers, including Burnside coefficients by free-edge weight.
    const py='import json,sys;sys.path.insert(0,"research");import parquet_dodecahedral_explorer_index as a;h=json.load(sys.stdin);print(json.dumps([x for x,p in a.placements(h)]))';
    const expected=JSON.parse(require('node:child_process').execFileSync(process.env.PYTHON||'python3.10',['-c',py],{cwd:root,input:JSON.stringify(host),encoding:'utf8'}));
    assert.equal(host.symmetries.length,120);
    assert.equal(new Set(host.symmetries.map(s=>s.join(','))).size,120);
    const digest=g=>JSON.stringify([g.U,g.T,g.M,g.phases,g.D,g.forced,g.free,g.actions,g.counts]);
    assert.deepEqual(Object.values(atlas).flat().map(digest).sort(),expected.map(digest).sort());
    for(const [key,groups] of Object.entries(atlas)){
      for(const g of groups){
        result.placements++;
        assert.equal(key,g.M.length+','+g.U.length);
        const free=g.free.reduce((m,e)=>m|1<<e,0);
        const required=g.forced.reduce((m,e)=>m|1<<e,0);
        assert.equal(free&required,0);
        for(const [k,n] of g.counts.entries()){
          if(n)result.blocks++;
          let previous=-1;
          for(let r=0;r<n;r++){
            const S=bevels(g,k,r);
            assert.equal(S.length,k+g.forced.length);
            let m=0;
            for(let j=0;j<S.length;j++)m|=1<<S[j];
            assert.equal(m&required,required);
            assert.equal(m&~(free|required),0);
            assert.equal(popcount(m),S.length);
            assert(m>previous);previous=m;
            assert.equal(locate(g,S),r);
            result.roundTrips++;
          }
        }
        const n=sum(g.counts);
        add(result.subtotals,key,n);result.types+=n;
      }
    }
    // The bare dodecahedron is its own singleton address, outside S.
    assert(read('explorer').includes('totals.bare = 1;'));
    add(result.subtotals,'bare',1);result.types++;result.singletons++;
  }else if(i===1||i===3){
    const [R,BR]=load('rot-data rot-index br-data br-index','[RotIndex,BrIndex]');
    const cores=i===1?R.cores:BR.cores;
    for(const c of cores){
      result.placements++;
      if(i===3)assert.equal(c.start,result.types+1);
      const list=R.masks(c);
      let index=0;
      for(const [k,n] of c.counts.entries()){
        if(n)result.blocks++;
        let previous=-1;
        for(let r=0;r<n;r++,index++){
          const m=list[index];
          assert(m>previous);previous=m;
          assert.equal(popcount(m),k);
          assert.equal(R.rank(c,m),index);
          if(i===3){
            const row=BR.type(c.start+index);
            assert.equal(row.core,c);assert.equal(row.mask,m);
          }
          result.roundTrips++;
        }
      }
      assert.equal(list.length,c.total);assert.equal(index,c.total);
      add(result.subtotals,(i===1?c.kind:c.b)+','+c.R.filter(v=>v>=30).length,index);
      result.types+=index;
    }
  }else{
    const [I,K,B]=load('ico-data ico-runs ico-rank ico-patterns bi-data bi-index','[IcoPatterns,IcoRank,BiIndex]');
    const rank=i===2?K:B,api=i===2?I:B;
    for(const c of api.cores){
      result.placements++;
      assert.equal(c.first,result.types+1);
      for(const [k,n] of c.by_openings.entries()){
        if(n)result.blocks++;
        assert.equal(api.start(c,k),result.types+1);
        let previous=-1;
        for(let r=0;r<n;r++){
          const id=++result.types;
          const row=api.lookup(id);
          assert.equal(row.ref,c);assert.equal(row.r,k);assert.equal(row.i,r);
          const m=row.mask;
          assert(m>previous);previous=m;
          assert.equal(popcount(m),k);
          assert.equal(rank.rank(c,m),r);
          result.roundTrips++;
        }
      }
      assert.equal(result.types,c.first+c.types-1);
      add(result.subtotals,i===2?c.cut.length:c.bevels.length+','+c.cut.length,c.types);
    }
  }
  assert.equal(result.types,T[i]);assert.equal(result.roundTrips+result.singletons,T[i]);
  assert.equal(sum(Object.values(result.subtotals)),T[i]);
  console.error(result.name,result.types,'ok',Math.round(performance.now()-start),'ms');
  return result;
}
if(isMainThread){
  const run=i=>new Promise((resolve,reject)=>{
    const job=new Worker(__filename,{workerData:i});
    job.on('message',resolve);job.on('error',reject);
    job.on('exit',code=>{if(code)reject(new Error(names[i]+' failed'));});
  });
  Promise.all(names.map((_,i)=>run(i))).then(families=>{
    const total=sum(families.map(f=>f.types)),roundTrips=sum(families.map(f=>f.roundTrips));
    assert.equal(total,53263576);assert.equal(roundTrips,total-1);
    const output={total,roundTrips,families};
    fs.mkdirSync(path.join(root,'tmp'),{recursive:true});
    fs.writeFileSync(path.join(root,'tmp/final-large.json'),JSON.stringify(output,null,2)+'\n');
    console.log(output);
  });
}else parentPort.postMessage(check(workerData));
