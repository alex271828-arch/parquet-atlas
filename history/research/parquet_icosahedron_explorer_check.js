// Run node research/parquet_icosahedron_explorer_check.js [directory] [optional list of asset names in script order].
// Independent combinatorial and geometric checks of the paired midpoint parameters.
'use strict';
const fs=require('node:fs'), path=require('node:path'), assert=require('node:assert/strict');
const root=path.resolve(__dirname,'..');
const dist=process.argv[2]||path.join(root,'output/dodecahedral-explorer/dist');
const read=file=>fs.readFileSync(path.join(dist,file),'utf8');
const original=JSON.parse(fs.readFileSync(path.join(root,'output/parquet-icosahedron-midpoint.json')));
const census=JSON.parse(fs.readFileSync(path.join(root,'output/parquet-construction-tree.json'))).tree.children.find(x=>x.label==='Midpoint cuts of the icosahedron');
const scripts=process.argv.length>3?process.argv.slice(3):
 !fs.existsSync(path.join(dist,'icosahedron.html')) ? ['ico-data.js','ico-runs.js','ico-rank.js','rot-geometry.js','ico-geometry.js'] :
 [...read('icosahedron.html').matchAll(/<script[^>]*\bsrc=["']([^"'?]+)(?:\?[^"']*)?["']/g)]
  .map(x=>x[1]).filter(f=>/^(?:ico-.+|rot-geometry|.*(?:solver|metric|realize|mesh).*)\.js$/.test(f)&&f!=='ico-map.js');
console.log('assets',scripts);
const body=scripts.map(read).join('\n;\n')+'\n;return [IcoData,IcoGeometry,IcoRank];';
const [D,G,R]=new Function(body)();
const {labels,edges,faces,group,cores}=D;
for (const k of ['labels','edges','faces','group']) assert.deepEqual(D[k],original[k]);
assert.equal(cores.length,82);
const sorted=vals=>[...vals].sort().join('');
const sum=a=>a.reduce((x,y)=>x+y,0);
const weight=x=>x.toString(2).replaceAll('0','').length;
const maskOf=es=>es.reduce((m,e)=>m|1<<edges.indexOf(e),0);
const cutBits=s=>[...s].reduce((m,ch)=>m|1<<labels.indexOf(ch),0);
const set=es=>[...new Set(es)].sort();
const transform=(perm,s)=>sorted([...s].map(v=>perm[labels.indexOf(v)]));
const move=(perm,m)=>{
 let x=0;
 while(m){
  x|=perm[31-Math.clz32(m&-m)];
  m&=m-1;
 }
 return x;
};
const schedules = new Map();
assert.equal(new Set(group).size,120);
for(const g of group){
 assert.equal(sorted(g),labels);
 const ge=edges.map(e=>transform(g,e));
 assert.deepEqual(ge.slice().sort(),edges);
 assert.deepEqual(faces.map(f=>transform(g,f)).sort(),faces);
 schedules.set(g,ge.map(e=>1<<edges.indexOf(e)));
}
for(const g of group) for(const h of group)
 assert(schedules.has([...h].map(v=>g[labels.indexOf(v)]).join('')));
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const sub=(a,b)=>[a[0]-b[0],a[1]-b[1],a[2]-b[2]];
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const norm=a=>Math.sqrt(dot(a,a));
const unit=a=>{const n=norm(a);return a.map(v=>v/n)};
const start=performance.now();
const stats={cuts:0,groups:0,orbits:0,bins:0,zeroBins:0,types:0,geometry:0,bruteMasks:0,bruteOrbits:0,
 moved:0,minEdge:Infinity,minSlack:Infinity,maxCosErr:0,maxPlaneErr:0,maxMs:0,meshMs:0};
const words=[['333'],['3366'],['3636','36666'],['333','3366','36666','666666']];
function geometry(c,m){
 const t=performance.now();
 const {vertices:p,faces:fs,opened,tips}=G.build(c,m);
 const dt=performance.now()-t;stats.meshMs+=dt;stats.maxMs=Math.max(stats.maxMs,dt);
 const k=c.cut.length,j=c.contacts.length,r=weight(m);
 assert.equal(p.length,12+4*k-j+r);
 assert.equal(fs.length,20+k);
 assert.equal(tips.length,12-k);
 assert.equal(opened.length,r);
 assert.equal(sorted(fs.filter(f=>f.kind==='panel').map(f=>labels[f.node])),c.cut);
 assert.deepEqual(fs.filter(f=>f.kind==='facet').map(f=>f.triangle).sort(),faces);
 assert.equal(sorted(tips.map(x=>labels[x.node])),[...labels].filter(c0=>!c.cut.includes(c0)).join(''));
 const oriented=new Map(),sites=p.map(()=>[]),stars=p.map(()=>[]);
 for(const {node,v} of tips) sites[v].push(labels[node]);
 for(const face of fs){
  const {v,angles}=face;
  assert.equal(angles.length,v.length);
  assert.equal(new Set(v).size,v.length);
  if(face.kind==='panel'){
   assert.equal(angles.join(''),'55555');
   for(const i of v)sites[i].push(labels[face.node]);
  } else {
   const cut=[...face.triangle].filter(ch=>c.cut.includes(ch)).length;
   const n=opened.filter(z=>[...edges[z.site]].every(ch=>face.triangle.includes(ch))).length;
   const w=words[cut][n];
   assert(w&&angles.length===w.length&&(w+w).includes(angles.join('')),'bad face word '+angles+' on '+face.triangle);
  }
  const directions=v.map((a,i)=>sub(p[v[(i+1)%v.length]],p[a]));
  const normal=unit(cross(directions[0],directions[1]));
  if (face.normal)assert(dot(normal,face.normal)>1-1e-8);
  for(let a=0;a<p.length;a++){
   const slack=dot(normal,sub(p[v[0]],p[a]));
   if(v.includes(a)){stats.maxPlaneErr=Math.max(stats.maxPlaneErr,Math.abs(slack));assert(Math.abs(slack)<1e-7)}
   else{stats.minSlack=Math.min(stats.minSlack,slack);assert(slack>1e-7,'nonconvex '+slack)}
  }
  for(let i=0;i<v.length;i++){
   const a=v[i],b=v[(i+1)%v.length],u=directions.at(i-1),w=directions[i];
   assert(!oriented.has(a*100+b));oriented.set(a*100+b,face);
   stars[a].push(angles[i]);
   const len=norm(w);
   stats.minEdge=Math.min(stats.minEdge,len);
   assert(len>1e-6&&dot(cross(u,w),normal)>0);
   const err=Math.abs(dot(u,w)/(norm(u)*len)-Math.cos(2*Math.PI/angles[i]));
   assert(err<1e-7,'angle error '+err);stats.maxCosErr=Math.max(stats.maxCosErr,err);
  }
 }
 assert.equal(oriented.size/2,30+5*k-j+r);
 const old=new Set(),opens=new Map();
 for(const [id,face] of oriented){
   const u=Math.floor(id/100),v=id%100,back=oriented.get(v*100+u);
   assert(back);
   if(u>v||face.kind!=='facet'||back.kind!=='facet')continue;
   assert(sites[u].length===1&&sites[v].length===1);
   const e=sorted([...sites[u],...sites[v]]);
   assert(!old.has(e));old.add(e);
   for(const ch of e)assert(face.triangle.includes(ch)&&back.triangle.includes(ch));
   if(c.contacts.includes(e))opens.set(e,[u,v]);
 }
 for(let i=0;i<p.length;i++){
  assert.equal(sorted(stars[i]),sites[i].length===2?'3355':c.cut.includes(sites[i][0])?'566':'33333');
  if(sites[i].length===2){
   const e=sorted(sites[i]);assert(c.contacts.includes(e)&&!old.has(e));old.add(e);
  }
 }
 assert.deepEqual([...old].sort(),edges);
 assert.equal(maskOf([...opens.keys()]),m);
 for(const x of opened)assert.deepEqual(x.v.slice().sort((a,b)=>a-b),opens.get(edges[x.site]));
 stats.geometry++;
}
function orbitCount(c,H){
 const tests=c.rule==='balance'?[maskOf(c.P),maskOf(c.N)]:[0,0];
 const available=maskOf(c.contacts);
 const induced=m=>!(m&~available)&&!!(m&tests[0])===!!(m&tests[1]);
 const acceptable=c.rule!=='cycles'?induced:m=>{
   const arcs=edges.flatMap((e,i)=>m&(1<<i)?[c.arcs[e]]:[]);
   return arcs.every(([a,b])=>{
     const visited=new Set([b]);
     for(const x of visited) for(const [u,v] of arcs) if(x===u)visited.add(v);
     return visited.has(a);
   });
 };
 // Independent exhaustive oracle for small cores, sparse random masks otherwise.
 const exhaustive=c.contacts.length<=15;
 const hist=c.by_openings.map(()=>[]);
 let seed=0x2bd3663d;
 const check=(m)=>{
   const valid=acceptable(m);
   assert.equal(Boolean(R.valid(c,m)),valid);
   const can=valid?Math.min(...H.map(g=>move(g,m))):null;
   assert.equal(R.canonical(c,m),can);
   if(!valid)assert.equal(R.rank(c,m),-1);
   if(m===can) hist[weight(m)].push(m);
   stats.bruteMasks++;
 };
 if(exhaustive){
   let m=0;
   do{check(m);m=(m-available)&available}while(m);
   assert.deepEqual(hist.map(a=>a.length),c.by_openings);
   stats.bruteOrbits+=sum(hist.map(a=>a.length));
 }else for(let i=0;i<256;i++)check(available&(seed=(Math.imul(seed,1664525)+1013904223)>>>0));
 for(let i=0;i<30;i++)check(1<<i);
 const seen=new Set();
 for(const [r,count] of c.by_openings.entries()){
  if(!count){stats.zeroBins++;continue}
  stats.bins++;
  assert.equal(R.unrank(c,r,count),null);
  if(process.env.FULL_CHECK){
    let last=-1;
    for(let i=0;i<count;i++){
      const mask=R.unrank(c,r,i);
      assert(mask>last&&Number.isInteger(mask)&&mask<(1<<30));
      last=mask;
      assert.equal(weight(mask),r);
      assert.equal(R.canonical(c,mask),mask);
      stats.checkedAll=(stats.checkedAll||0)+1;
    }
  }
  let prev=-1;
  for(const i of [...new Set([0,count-1,Math.floor(count/2),Math.floor(count*.382)])].sort((a,b)=>a-b)){
    try{
     const m=R.unrank(c,r,i);
     assert(Number.isInteger(m)&&m>=0&&m>prev&&m<(1<<30)&&!seen.has(m));
     seen.add(m);prev=m;
     assert.equal(weight(m),r);
     if(exhaustive)assert.equal(m,hist[r][i]);
     assert(acceptable(m));
     assert.equal(R.rank(c,m),i);
     assert.equal(R.canonical(c,m),m);
     for(const g of H){
       const img=move(g,m);
       assert(m<=img&&acceptable(img));
       assert.equal(R.canonical(c,img),m);
       assert.equal(R.rank(c,img),i);
       stats.moved++;
     }
     geometry(c,m);
    }catch(err){console.error('failure at core',c.cut,r,i);throw err}
  }
 }
}
const cuts=new Set(),byK=Array(13).fill(0);
for(const c of cores){
 const ref=original.cores.find(row=>row.cut===c.cut);
 for(const key of Object.keys(ref))assert.deepEqual(c[key],ref[key]);
 assert.equal(sum(c.by_openings),c.types);
 assert.deepEqual(c.contacts,edges.filter(e=>[...e].every(s=>c.cut.includes(s))));
 const orbit=set(group.map(g=>transform(g,c.cut)));
 const H=group.filter(g=>transform(g,c.cut)===c.cut).map(g=>schedules.get(g));
 assert.equal(orbit.length*H.length,120);
 assert.equal(H.length,c.stabilizer);
 assert.equal(Math.min(...orbit.map(cutBits)),cutBits(c.cut));
 for(const y of orbit){assert(!cuts.has(y));cuts.add(y)}
 stats.groups+=H.length;stats.orbits++;stats.types+=c.types;byK[c.cut.length]+=c.types;
 orbitCount(c,H);
}
stats.cuts=cuts.size;
assert.equal(cuts.size,4096);
assert.equal(stats.types,10378824);
if(process.env.FULL_CHECK)assert.equal(stats.checkedAll,stats.types);
assert.deepEqual(byK,census.children.map(x=>x.types));
console.log(stats,'in seconds',(performance.now()-start)/1000);
for(const c of cores.filter(c=>c.cut.length>=11)){
 const r=c.by_openings.indexOf(Math.max(...c.by_openings)),count=c.by_openings[r];
 const lat=[];
 for(let j=0;j<100;++j){
   const i=(j*209971+876311)%count;
   const t=performance.now();
   const m=R.unrank(c,r,i);
   assert.equal(R.rank(c,m),i);
   lat.push(performance.now()-t);
 }
 lat.sort((a,b)=>a-b);
 console.log({cuts:c.cut.length,open:r,count,roundTripMs:{median:lat[50],p95:lat[95],max:lat[99]}});
}
