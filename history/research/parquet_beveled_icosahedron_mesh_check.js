// Run with Node for a sample at every opening count on every core.
// Add --all for every candidate orbit, including the excluded masks.
// Workers can split a full run using --part=0/4, --part=1/4, etc.
'use strict';
const fs=require('node:fs'), path=require('node:path');
const dir=path.join(__dirname,'../output/dodecahedral-explorer/dist');
const scripts=['ico-data','ico-geometry','rot-geometry','br-geometry','bi-geometry']
  .map(s=>fs.readFileSync(path.join(dir,s+'.js'),'utf8')).join('\n');
const [I,G]=new Function(scripts+'\nreturn [IcoData,BiGeometry]')();
const data=require('../output/parquet-beveled-icosahedral-cuts.json');
const full=process.argv.includes('--all');
const shard=process.argv.find(x=>x.startsWith('--part='));
const [part,count]=(shard?shard.slice(7):'0/1').split('/').map(Number);
assert(Number.isInteger(part) && Number.isInteger(count) && part>=0 && part<count,'invalid part');
const asMask=words=>words.reduce((m,e)=>m|1<<I.edges.indexOf(e),0);
const transform=(word,g)=>Array.from(word,x=>g[I.labels.indexOf(x)]).sort().join('');
const perms=I.group.map(g=>I.edges.map(e=>1<<I.edges.indexOf(transform(e,g))));
function move(m,permutation) {
  let result=0;
  for(;m;m&=m-1) result|=permutation[31-Math.clz32(m&-m)];
  return result;
}
function size(m) {
  let n=0;
  for(;m;m&=m-1) ++n;
  return n;
}
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const sub=(a,b)=>a.map((v,i)=>v-b[i]);
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const norm=a=>Math.sqrt(dot(a,a));
let stats={total:0,ms:0,minEdge:Infinity,worstRadian:0,worstAngle:0,worstPlane:0,nearestNonface:Infinity,largestRatio:0};
function assert(cond,msg) {if(!cond) throw new Error(msg)}
function check(c,mask) {
  const start=performance.now();
  const {vertices:p,faces:f,tips:t,opened:o,splitTips:st}=G.build(c,mask);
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
      stats.worstRadian=Math.max(stats.worstRadian,Math.abs(Math.acos(dot(u,w)/(l*norm(w)))-angle));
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
  const tips=new Set(t.concat(st).map(x=>x.node));
  assert(tips.size===12-c.cut.length && t.length+st.length===tips.size,'tip count');
  for(const x of c.cut) assert(!tips.has(I.labels.indexOf(x)),'cut tip');
  const rect=f.filter(face=>face.kind==='rectangle');
  assert(rect.length===c.bevels.length && st.length===2*rect.length,'bevel count');
  for(const {bevel,v,angles} of rect) {
    assert(v.length===4 && angles.every(a=>a===4),'rectangle angles');
    assert(c.bevels.includes(I.edges[bevel]),'bevel site');
    for(const node of G.ends(bevel)) {
      const t=st.find(x=>x.node===node && x.bevel===bevel);
      assert(t && t.v.length===2 && t.v.every(i=>v.includes(i)),'split tip');
    }
  }
  let seen=0;
  for(const {site,v} of o) {
    seen|=1<<site;
    assert(v.length===2 && edges.has(v[0]*100+v[1]),'opened');
  }
  assert(mask===seen,'opening count');
}

assert(I.labels===data.labels && ['edges','faces','group'].every(k=>I[k].join()===data[k].join()),'labelling');
let accepted=0, excluded=0, rejected=0;
for(const [i,c] of data.cores.entries()) {
  const available=asMask(c.contacts), bevels=asMask(c.bevels), P=asMask(c.P), N=asMask(c.N);
  const group=perms.filter((p,j)=>transform(c.cut,I.group[j])===c.cut && move(bevels,p)===bevels);
  assert(group.length===c.stabilizer,'stabilizer');
  const hist=c.by_openings.map(()=>0);
  let m=0;
  do {
    if(group.some(g=>move(m,g)<m)) continue;
    const valid=c.rule==='free' || (c.rule==='required'?!!(m&P):!!(m&P)===!!(m&N));
    if(valid) {
      const s=size(m), rank=hist[s]++, n=c.by_openings[s];
      if(accepted++%count!==part) continue;
      if(full || rank===0 || rank===(n>>1) || rank===n-1) {
        try { check(c,m); }
        catch (e) { throw new Error('core '+i+', mask '+m+': '+e.message); }
      }
    } else if (excluded++%count===part && full) {
      const previous={...stats};
      let error;
      try { check(c,m); } catch (e) { error=e; }
      assert(error && /positive edge lengths|bad angle|nonconvex|tiny or broken|nonplanar|inward/.test(error.message),
        'Unexpected result on excluded '+c.core+', '+m+' '+error);
      stats=previous;
      rejected++;
    }
  } while ((m=(m-available)&available)!==0);
  assert(hist.join()===c.by_openings.join(),'histogram '+i);
}
assert(accepted===1094453 && excluded===28609 && data.cores.length===1003,'candidate totals');
if(full) assert(stats.total===Math.ceil((accepted-part)/count) && rejected===Math.ceil((excluded-part)/count),'partition');
console.log({full,part,count,accepted,excluded,rejected,...stats});
