// Regenerate or verify the sparse index for the 82 midpoint-cut patterns.
//   node research/parquet_icosahedron_explorer_index.js [directory with ico-rank.js] [--write]
// Without --write the existing ico-runs.js must match exactly.
// Input comes from research/parquet_icosahedron_midpoint.py. No dependencies.
'use strict';
const fs=require('node:fs'), path=require('node:path'), assert=require('node:assert/strict');
const root=path.resolve(__dirname,'..','output');
const dir=process.argv.slice(2).find(x=>x!=='--write') || path.join(root,'dodecahedral-explorer','dist');
const src=f=>path.join(dir,f);
const IcoData=JSON.parse(fs.readFileSync(path.join(root,'parquet-icosahedron-midpoint.json'),'utf8'));
const block=65536;
const weight=m=>{
  m -= (m>>>1)&0x55555555;
  m = (m&0x33333333)+((m>>>2)&0x33333333);
  return (((m+(m>>>4))&0x0f0f0f0f)*0x01010101)>>>24;
};
function relabel(g,edge) {
  return [...edge].map(i=>g[parseInt(i,16)]).sort().join('');
}
function stabilizer(core) {
  const H=IcoData.group.filter(g=>[...core.cut].every(x=>core.cut.includes(g[parseInt(x,16)])));
  assert.equal(H.length,core.stabilizer);
  return H;
}
// Independently check cycles by transitive closure on the six directed nodes.
function circulation(mask,arcs) {
  const reach=[1,2,4,8,16,32];
  for(let m=mask;m;m&=m-1) {
    const [a,b]=arcs[31-Math.clz32(m&-m)];
    reach[a]|=1<<b;
  }
  for(let i=0;i<6;i++)for(let j=0;j<6;j++)if(reach[j]&(1<<i))reach[j]|=reach[i];
  for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if(!!(reach[i]&(1<<j))!==!!(reach[j]&(1<<i)))return false;
  return true;
}
function runs(core) {
  // Compact edge coordinates preserve the numerical order of the host masks.
  const edges=core.contacts;
  assert.deepEqual(edges,IcoData.edges.filter(([a,b])=>core.cut.includes(a)&&core.cut.includes(b)));
  const map=s=>s.reduce((a,e)=>a|(1<<edges.indexOf(e)),0);
  const P=map(core.P||[]),N=map(core.N||[]);
  const arcs=core.arcs && edges.map(e=>core.arcs[e]);
  const H=stabilizer(core).filter(g=>g!==IcoData.labels).reverse();
  // Three ten-bit lookups give the image of a 30-bit mask.
  const T=new Uint32Array(3072*H.length);
  H.forEach((g,j)=>{
    const perm=edges.map(e=>1<<edges.indexOf(relabel(g,e)));
    for(let a=0;a<30;a+=10){
      const offset=j*3072+(a/10)*1024;
      for(let i=1;i<1024;i++)T[offset+i]=T[offset+(i&(i-1))]|perm[a+31-Math.clz32(i&-i)];
    }
  });
  const len=2**edges.length;
  const rows=Array.from({length:edges.length+1},()=>[]), counts=rows.map(()=>0);
  prefix: for(let x=0;x<len;x+=block) {
    // Every completion in [x,y] is a submask of y. If some g(y)<x then
    // g(m)<=g(y)<x<=m for the entire block, so no representative is lost.
    const y=Math.min(x+block,len)-1;
    const a=y&1023,b=1024+((y>>>10)&1023),c=2048+(y>>>20);
    for(let j=0;j<T.length;j+=3072)if((T[j+a]|T[j+b]|T[j+c])<x)continue prefix;
    const sizes=new Uint16Array(edges.length+1);
    candidate: for(let m=x;m<=y;m++){
      if(!!(P&m)!==!!(N&m))continue;
      const a=m&1023,b=1024+((m>>>10)&1023),c=2048+(m>>>20);
      for(let j=0;j<T.length;j+=3072)if((T[j+a]|T[j+b]|T[j+c])<m)continue candidate;
      if(arcs&&!circulation(m,arcs))continue;
      sizes[weight(m)]++;
    }
    for(let k=0;k<rows.length;k++)if(sizes[k]){
      rows[k].push(x/block,counts[k]);
      counts[k]+=sizes[k];
    }
  }
  assert.deepEqual(counts,core.by_openings);
  return rows;
}
const start=performance.now();
const result=Object.fromEntries(IcoData.cores.map(c=>[c.cut,runs(c)]));
let out = '// Sparse index into opening patterns. Each pair gives a 16-bit-suffix block and its first rank.\nconst IcoRuns = {\n';
for (const [cut,counts] of Object.entries(result)) {
  out+=JSON.stringify(cut)+':[\n';
  for (const row of counts)out+='['+row.join(',')+'],\n';
  out+='],\n';
}
out+='};\n';
if(process.argv.includes('--write'))fs.writeFileSync(src('ico-runs.js'),out);
assert.equal(fs.readFileSync(src('ico-runs.js'),'utf8'),out);
const R=eval(out+fs.readFileSync(src('ico-rank.js'),'utf8')+'\n;IcoRank');
let patterns=0,buckets=0,roundtrips=0,symmetries=0;
for(const core of IcoData.cores){
  const H=stabilizer(core).map(g=>IcoData.edges.map(e=>1<<IcoData.edges.indexOf(relabel(g,e))));
  for(const [r,count] of core.by_openings.entries()){
    let previous=-1;
    const row=result[core.cut][r];
    buckets+=row.length/2;
    let j=0;
    for(let i=0;i<count;i++){
      const m=R.unrank(core,r,i);
      if(m<=previous || weight(m)!==r)throw Error('Invalid order for '+core.cut+' at '+r+'/'+i);
      previous=m;
      if(i===row[j+1] || i+1===count || i+1===row[j+3]) {
        assert.equal(R.rank(core,m),i);
        assert.equal(R.canonical(core,m),m);
        roundtrips++;
      }
      if(i===0 || i===count-1 || i===count>>>1){
        for(const perm of H){
          let image=0;
          for(let bits=m;bits;bits&=bits-1)image|=perm[31-Math.clz32(bits & -bits)];
          assert.equal(R.rank(core,image),i);
          symmetries++;
        }
      }
      if(i+1===row[j+3])j+=2;
      patterns++;
    }
    assert.equal(R.unrank(core,r,count),null);
  }
}
assert.equal(patterns,10378824);
console.log({cores:IcoData.cores.length,buckets,patterns,roundtrips,symmetries,seconds:(performance.now()-start)/1000});
