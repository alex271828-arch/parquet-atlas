// Run with Node to check a sample on every core or add --all for all
// symmetry-reduced masks, including those excluded by the closure rules.
'use strict';
const fs=require('node:fs'), path=require('node:path');
const dir=path.join(__dirname,'../output/dodecahedral-explorer/dist');
const scripts=['rot-data','rot-index','rot-geometry','br-data','br-index','br-geometry']
  .map(s=>fs.readFileSync(path.join(dir,s+'.js'),'utf8')).join('\n');
const [R,B,G]=new Function(scripts+'\nreturn [RotIndex,BrIndex,BrGeometry]')();
const full=process.argv.includes('--all');
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const sub=(a,b)=>a.map((v,i)=>v-b[i]);
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const norm=a=>Math.sqrt(dot(a,a));
let stats={total:0,ms:0,minEdge:Infinity,worstRadian:0,worstAngle:0,worstPlane:0,nearestNonface:Infinity,largestRatio:0,bad:0};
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
  assert(c.R.length===t.length+2*c.bevels.length && t.every(x=>c.R.includes(x.node)),'restorations');
  assert(f.filter(r=>r.kind==='rectangle').every(r=>r.angles.every(k=>k===4)),'rectangle angles');
  let seen=0;
  for(const {site,v} of o) {
    seen|=1<<site;
    assert(v.length===2 && edges.has(v[0]*100+v[1]),'opened');
  }
  assert(mask===seen,'opening count');
}

let rejected=0, verified=0;
for (const core of B.cores) {
  const masks=R.masks(core);
  if (full) {
    const allowed=new Set(masks);
    let mask=0;
    do {
      if (core.group.some(g=>R.move(mask,g)<mask)) continue;
      if (allowed.delete(mask)) {
        check(core,mask);
        verified++;
      } else {
        // A mask outside the index should either be insoluble or
        // violate at least one strict geometric condition.
        const previous={...stats};
        let error;
        try { check(core,mask); } catch (ex) {error=ex;}
        assert(error && /positive edge lengths|bad angle|nonconvex|tiny or broken|nonplanar|inward/.test(error.message),
          'Unexpected result on excluded '+core.uid+', '+mask+' '+error);
        stats=previous;
        rejected++;
      }
    } while ((mask=(mask-core.available)&core.available));
    assert(!allowed.size,'Unused masks on '+core.uid);
  } else {
    let offset=0;
    for (const n of core.counts) {
      if (n) for (const i of new Set([0,n>>1,n-1])) check(core,masks[offset+i]);
      offset+=n;
    }
  }
}
if (full) assert(verified===1361433 && rejected===86471,'Candidate totals');
console.log({full,cores:B.cores.length,rejected,...stats});
