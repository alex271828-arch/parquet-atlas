// Run node research/parquet_rotunda_explorer_check.js [directory with the JS assets].
const fs = require('node:fs'), path = require('node:path'), assert = require('node:assert/strict');
const source = f => fs.readFileSync(path.join(process.argv[2] || path.resolve(__dirname,'../output/dodecahedral-explorer/dist'), f), 'utf8');
const R = eval(source('rot-data.js')+'\n'+source('rot-index.js')+'\n;RotIndex');
const total = R.cores.reduce((s,c)=>s+c.total,0);
assert.equal(total,17463561);
assert.equal(R.joins.length,26);
assert.equal(R.cores.length,779);
let combinations=0,valid=0, canonical=0, moved=0, worst=0;
const seen = new Set();
const started=performance.now();
for (const c of R.cores) {
    const t=performance.now();
    const entries=R.masks(c);
    worst=Math.max(worst,performance.now()-t);
    assert.equal(entries.length,c.total);
    assert.equal(c.sites.reduce((e,i)=>e|1<<i,0),c.available);
    assert.equal(c.counts.length,21);
    assert.equal(c.counts.reduce((a,b)=>a+b,0),entries.length);
    assert.equal(c.symmetry,c.group.length);
    const key = (R,S) => c.kind+'/'+R.slice().sort().join(',')+'/'+S.slice().sort().join(',');
    const allImages=R.joins.find(j=>j.kind===c.kind).cores[0].group;
    const startMask=entries[0], endMask=entries.at(-1);
    const orbit=new Set();
    for (const g of allImages) {
       const r=c.R.map(i=>g[i]), s=c.S.map(i=>g[i]), label=key(r,s);
       orbit.add(label);
       assert(!seen.has(label));
       for (const m of [startMask,endMask,entries[entries.length>>1]]) {
         const n=R.move(m,g);
         const inv=R.locate(c.kind,r,s,n);
         assert(inv && inv.core===c && inv.mask===m && R.move(n,inv.permutation)===m);
         moved++;
       }
    }
    assert.equal(orbit.size*c.symmetry,allImages.length);
    for (const label of orbit) seen.add(label);
    const histogram=Array(21).fill(0);
    const visited=new Uint8Array(1<<20);
    let prev=-1,lastSize=-1;
    for(let i=0;i<entries.length;i++) {
        const m=entries[i], k=m.toString(2).split('1').length-1;
        if(k!==R.popcount(m) || k<lastSize || k===lastSize && m<=prev || visited[m])throw Error('Ordering');
        if (i===0 || i===entries.length-1 || k!==lastSize || i%4001===0) {
           assert.equal(R.rank(c,m),i);
           for (const g of c.group) assert.equal(R.rank(c,R.move(m,g)),i);
        }
        histogram[k]++;
        prev=m;
        lastSize=k;
        visited[m]=1;
        canonical++;
    }
    assert.deepEqual(histogram,c.counts);
    // Independent validation on every labelled subset before orbit reduction.
    const limit=1<<c.sites.length;
    for (let n=0;n<limit;n++) {
        combinations++;
        let x=n,mask=0;
        while(x) {
            const j=31-Math.clz32(x & -x);
            mask |= 1 << c.sites[j];
            x&=x-1;
        }
        const y=R.canonical(c,mask);
        if (y===null) {
            if (visited[mask]) throw Error('Forbidden mask');
        } else {
            valid++;
            if (!visited[y] || (mask===y)!==!!visited[mask]) throw Error('Missing or duplicate');
        }
    }
}
assert.equal(seen.size,4*5**5+4*4);
console.log({combinations,valid,canonical,moved,labelledCores:seen.size,worstMs:worst,elapsedSeconds:(performance.now()-started)/1000});

{
const G=eval(source('rot-geometry.js')+';RotGeometry');
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const sub=(a,b)=>a.map((v,i)=>v-b[i]);
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const norm=a=>Math.sqrt(dot(a,a));
let stats={total:0,ms:0,minEdge:Infinity,worstAngle:0,worstPlane:0,nearestNonface:Infinity,largestRatio:0,bad:0};
function assert(cond,msg) {if(!cond) throw new Error(msg)}
function check(c,mask) {
  const start=performance.now();
  const {vertices:p,faces:f,tips:t,opened:o}=G.build(c,mask);
  stats.ms+=performance.now()-start;
  ++stats.total;
  const edges=new Set();
  let mx=0,mn=Infinity;
  for(const face of f) {
    const {v,normal,angles}=face;
    assert(v.length>=3 && v.length===new Set(v).size,'short or repeated vertex face');
    for(let i=0;i<v.length;++i) {
      const j=(i+1)%v.length, k=(i+2)%v.length;
      const u=sub(p[v[j]],p[v[i]]), w=sub(p[v[k]],p[v[j]]);
      const l=norm(u);
      mn=Math.min(mn,l); mx=Math.max(mx,l);
      const angle=2*Math.PI/angles[j];
      const err=Math.abs(dot(u,w)/(l*norm(w))-Math.cos(angle));
      stats.worstAngle=Math.max(stats.worstAngle,err);
      assert(err<1e-7,'bad angle '+err);
      assert(dot(cross(u,w),normal)>0,'inward');
      const key=v[i]*100+v[j];
      assert(!edges.has(key),'duplicate');
      edges.add(key);
    }
    for(let i=0;i<p.length;++i){
      const distance=dot(sub(p[v[0]],p[i]),normal);
      if(v.includes(i)){
        stats.worstPlane=Math.max(stats.worstPlane,Math.abs(distance));
        assert(Math.abs(distance)<1e-7,'nonplanar');
      } else {
        stats.nearestNonface=Math.min(stats.nearestNonface,distance);
        assert(distance>1e-7,'nonconvex');
      }
    }
  }
  assert(mn>0.001,'tiny or broken');
  stats.minEdge=Math.min(stats.minEdge,mn);
  stats.largestRatio=Math.max(stats.largestRatio,mx/mn);
  assert(p.length+f.length===2+edges.size/2,'Euler');
  for(const e of edges) assert(edges.has((e%100)*100+Math.floor(e/100)),'reverse');
  assert(c.R.length===t.length && c.R.every(x=>t.some(z=>z.node===x)),'restorations');
  let seen=0;
  for(const {site,v} of o) {
    seen|=1<<site;
    assert(v.length===2 && edges.has(v[0]*100+v[1]),'opened');
  }
  assert(mask===seen,'opening count');
}
let seed=0xDECAFBAD;
for(const c of R.cores) {
  const m=R.masks(c);
  const v=new Set([m[0],m[m.length-1],m[Math.floor(m.length/2)]]);
  for(let i=0;i<Number(process.argv[3]||4);++i) v.add(m[(seed=(Math.imul(seed,1664525)+1013904223)>>>0)%m.length]);
  for(const x of v) {
    try{check(c,x)}catch(e){
      console.error(c.id,c.kind,c.word,c.R,c.S,x,e.stack);
      throw e;
    }
  }
}
console.log(stats,'ms/model',stats.ms/stats.total);
for(const c of R.cores) {
  const m=R.masks(c);
  const x=m[Math.floor(0.42*m.length)];
  const full=R.joins.find(j=>j.kind===c.kind).cores[0].group;
  for(const g of full) {
    let mask=0;
    for(const v of c.sites) if(x&(1<<v)) mask|=1<<g[v];
    check({...c,R:c.R.map(i=>g[i]),S:c.S.map(i=>g[i])},mask);
  }
}
console.log('Labelled symmetries',stats,'ms/model',stats.ms/stats.total);

}
