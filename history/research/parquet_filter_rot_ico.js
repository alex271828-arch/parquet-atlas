// Run node research/parquet_filter_rot_ico.js after the final bridge audits.
// Each file holds one positive Uint32LE per viewer ordinal. Bit i denotes
// presence of the complete cyclic angle word at final-pass.json angle_words[i].
'use strict';
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
const {createHash}=require('node:crypto');
const {Worker,isMainThread,workerData,parentPort}=require('node:worker_threads');
const root=path.resolve(__dirname,'..'),tmp=path.join(root,'tmp');
const load=name=>fs.readFileSync(path.join(root,'output/dodecahedral-explorer/dist',name+'.js'),'utf8');
const audit=name=>JSON.parse(fs.readFileSync(path.join(tmp,'final-'+name+'.json'),'utf8'));
const {angle_words:words,passes,rows,row_totals:totals}=audit('pass');

// Preserve the cyclic positions of the corners. In particular 3366 (Z)
// and 3636 (A) have different dihedral orbits, despite equal multiplicities.
const bitOf=new Map();
words.forEach((w,i)=>{
  for(const s of [w,w.slice().reverse()])for(let j=0;j<w.length;++j) {
    const key=s.slice(j).concat(s.slice(0,j)).join(',');
    assert(!bitOf.has(key)||bitOf.get(key)===(1<<i));
    bitOf.set(key,1<<i);
  }
});
function faceBit(angles) {
  const key=angles.join(','),b=bitOf.get(key);
  if(!b)throw new Error('Unexpected angle word '+key);
  return b;
}
assert.equal(faceBit([6,3,3,6]),1<<passes.indexOf('Z'));
assert.equal(faceBit([6,3,6,3]),1<<passes.indexOf('A'));

// A site has two endpoints, each labelled 6 in both incident faces.
// Closing it replaces that adjacent pair by one 3. These pairs are
// disjoint, so at most three sites can affect one face. Enumerate each
// local subset once, retaining cyclic order across the last-to-first edge.
function compile(mesh) {
  const used=new Map(mesh.opened.map(e=>[e.site,0])),data=[],faces=[];
  let fixed=0;
  for(const {v,angles} of mesh.faces) {
    const local=[],start=Array(v.length).fill(0);
    assert.equal(angles.length,v.length);
    for(const {site,v:[a,b]} of mesh.opened) {
      const i=v.indexOf(a),j=v.indexOf(b);
      if(i<0||j<0)continue;
      const l=(i+1)%v.length===j?i:j;
      assert.equal(v[(l+1)%v.length],l===i?b:a);
      assert.equal(angles[i],6);assert.equal(angles[j],6);
      assert(!start[l]&&!start[(l+1)%v.length]&&!start[(l+v.length-1)%v.length]);
      start[l]=1<<site;
      local.push(1<<site);
      used.set(site,used.get(site)+1);
    }
    assert(local.length<=3);
    const base=data.length;
    const [x=0,y=0,z=0]=local;
    if(local.length){
      data.push(x,y,z);
      for(let p=0;p<8;++p){
        const closed=(p&1?x:0)|(p&2?y:0)|(p&4?z:0);
        const w=[];
        for(let j=0;j<v.length;j++) {
          if(start[(j+v.length-1)%v.length]&closed)continue;
          w.push(start[j]&closed?3:angles[j]);
        }
        data.push(faceBit(w));
      }
      faces.push({base});
    }else{
      const bit=faceBit(angles);
      faces.push({bit});fixed|=bit;
    }
  }
  for(const n of used.values())assert.equal(n,2);
  const a=Uint32Array.from(data);
  function presence(m){
    let out=fixed;
    for(let j=0;j<a.length;j+=11){
      const k=(m&a[j]?0:1)|(m&a[j+1]?0:2)|(m&a[j+2]?0:4);
      out|=a[j+3+k];
    }
    return out;
  }
  function verify(body,m,expected){
    assert.equal(body.opened.reduce((n,e)=>n|(1<<e.site),0),m);
    assert.equal(body.faces.length,faces.length);
    let observed=0;
    for(let i=0;i<faces.length;i++){
      const {bit,base:j}=faces[i];
      const actual=faceBit(body.faces[i].angles);
      const predicted=bit||a[j+3+(m&a[j]?0:1)+(m&a[j+1]?0:2)+(m&a[j+2]?0:4)];
      assert.equal(actual,predicted);
      observed|=actual;
    }
    assert.equal(observed,expected);
  }
  return {presence,verify};
}

function rotundaCells(R) {
  // Use the viewer's own cell loop including its join order and pole test.
  // The generated data are in core order, which is different from cell order.
  const app=load('rotundas');
  const kinds=app.match(/const kinds = (\[[^;]+\]);/)[1];
  const poles=app.match(/const poles = ([^;]+);/)[1];
  const ordering=app.slice(app.indexOf('const cells = []'),app.indexOf('function diagram'))
      .replace(/const tr=.+\n\s*tr.innerHTML=.+\n/,'')
      .replace(/const button=document[\s\S]*?tr.insertCell\(\).append\(button\);/,'');
  const cells=new Function('cores','const kinds='+kinds+',poles='+poles+';'+ordering+
      'return cells;')(R.cores);
  assert.equal(cells.length,15);
  assert.equal(new Set(cells.flatMap(c=>c.list)).size,R.cores.length);
  return cells;
}

function run(f) {
  const clock=performance.now();
  const assets='rot-data rot-index rot-geometry ico-data ico-runs ico-rank ico-patterns ico-geometry '+
               'br-data br-index br-geometry bi-data bi-index bi-geometry';
  const [R,RG,I,IG,BR,BRG,BI,BIG]=new Function(assets.split(' ').map(load).join('\n;\n')+
      '\nreturn [RotIndex,RotGeometry,IcoPatterns,IcoGeometry,BrIndex,BrGeometry,BiIndex,BiGeometry]')();
  const index=[null,null,R,I,BR,BI][f],G=[null,null,RG,IG,BRG,BIG][f];
  const cells=f===2?rotundaCells(R):null;
  const cores=cells?cells.flatMap(t=>t.list):index.cores;
  const total=totals[f-1],out=Buffer.alloc(total*4),first=words.map(()=>0),freq=new Map();
  let offset=0,checked=0;
  for(const c of cores){
    const rot=f===2||f===4;
    const start=f===2?cells[c.cell].base+c.start:(f===4?c.start:c.first);
    assert.equal(start,offset+1);
    const n=rot?c.total:c.types,full=rot?c.available:index.maskOf(c.contacts);
    const masks=rot?R.masks(c):null;
    const mesh=G.build(c,full),rule=compile(mesh);
    const samples=new Set([0,n-1,Math.floor(n/2)]);
    for(let i=0;i<n;i++){
      const m=rot?masks[i]:index.lookup(start+i).mask;
      assert.equal(m&~full,0);
      if(i===n-1)assert.equal(m,full);
      const b=rule.presence(m);
      assert(b!==0);
      const k=31-Math.clz32(b&-b);
      first[k]++;
      if(samples.has(i)||!freq.has(b)){
        if(f===4){
          const row=BR.type(start+i);
          assert.equal(row.core,c);assert.equal(row.mask,m);
        }
        if(f===2)assert.equal(R.rank(c,m),i);
        rule.verify(m===full?mesh:G.build(c,m),m,b);
        ++checked;
      }
      freq.set(b,1+(freq.get(b)||0));
      out.writeUInt32LE(b,4*offset++);
    }
  }
  assert.equal(offset,total);
  assert.deepEqual(first,rows[f-1]);
  // Cross-check every non-B address against the prior canonical-map audit.
  let laterChecked=0;
  const check=(n,pass)=>{
    const b=out.readUInt32LE((n-1)*4);
    assert.equal(passes[31-Math.clz32(b&-b)],pass);
    ++laterChecked;
  };
  if(f===2||f===3){
    for(const r of Object.values(audit('bridge-later').later))if(r.family===f){
      const c=index.cores[r.index];
      check((f===2?cells[c.cell].base+c.start:c.first)+r.rank,r.sector);
    }
  }else{
    for(const r of audit('bevel-bridge').cores)if(r.family===f){
      for(const sample of r.samples)if(!sample.isB)check(sample.n,sample.sector);
    }
  }
  assert.equal(laterChecked,total-first[passes.indexOf('B')]);
  const counts=words.map((_,i)=>[...freq].reduce((s,[b,n])=>s+((b>>i)&1?n:0),0));
  const summary={family:f,types:total,cores:cores.length,viewerChecks:checked,laterChecked,first,
    presence:counts,distinctMasks:freq.size,histogram:Object.fromEntries(freq),
    sha256:createHash('sha256').update(out).digest('hex')};
  if(cells)summary.cells=cells.map(({kind,p,base,total})=>({kind,p,base,total}));
  const file=path.join(tmp,'filter-'+f+'.bin');
  fs.writeFileSync(file+'.part',out);fs.renameSync(file+'.part',file);
  console.log(file,total,'types',checked,'geometry checks',freq.size,'masks',Math.round(performance.now()-clock),'ms');
  return summary;
}
if(isMainThread){
  const launch=f=>new Promise((resolve,reject)=>{
    const job=new Worker(__filename,{workerData:f});
    job.on('message',resolve);job.on('error',reject);
    job.on('exit',code=>{if(code)reject(new Error('Worker failed for '+f));});
  });
  Promise.all([2,3,4,5].map(launch)).then(summary=>{
    fs.writeFileSync(path.join(tmp,'filter-rot-ico.json'),JSON.stringify({passes,summary},null,2)+'\n');
  });
}else parentPort.postMessage(run(workerData));
