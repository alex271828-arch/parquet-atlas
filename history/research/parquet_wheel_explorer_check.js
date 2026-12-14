// Validate exactly the serialized geometry and browser numbering.
const fs=require('fs'), assert=require('node:assert/strict'), vm=require('vm');
const dir=__dirname+'/../output/dodecahedral-explorer/dist/';
const W=vm.runInNewContext(['wheel-data.js','wheel-index.js'].map(f=>fs.readFileSync(dir+f,'utf8')).join('\n')+'\nWheels;');
const {templates,cores,types,mesh,count,labelled,rules,available}=W;
assert.equal(templates.length,65);
assert.equal(templates[64].first,30828);
assert.equal(cores.length,532);assert.equal(types.length,34325);
const sub=(a,b)=>a.map((v,j)=>v-b[j]);
const dot=(a,b)=>a.reduce((s,v,i)=>s+b[i]*v,0);
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const unit=a=>a.map(x=>x/Math.hypot(...a));
let maxCos=0,maxPlane=0,minSlack=Infinity,all=0,states=0;
const seen=new Set(),sectors={};
for(const t of templates) {
  const data=JSON.parse(fs.readFileSync(dir+'wheels/'+t.number+'.json','utf8'));
  assert.equal(data.length,t.cores.length);
  for(const [tips,{c}] of t.placements){
    const a=available(t,tips);
    const {positive,pairs}=rules({t,c,tips});
    for(let k=a;;k=(k-1)&a){
      const valid=positive.every(x=>k&x)&&pairs.every(([p,q])=>!!(k&p)===!!(k&q));
      assert.equal(t.lookup.has(W.key(tips,k)),valid);
      if(!k)break;
    }
  }
  for(const s of t.lookup.values()){
    const {n,tips,open,c,idx}=s;
    assert.equal(labelled(n,tips,open),s);assert.equal(types[n].c,c);
    assert.equal(types[n].idx,idx);
    const {vertices:v,faces,opened,tips:marks}=mesh(s,data);
    assert.equal(opened.length,count(open));
    assert.equal(marks.length,count(tips));
    const edges=new Set();
    for(const f of faces){
      const p=f.v.map(i=>v[i]), l=p.length;
      const z=unit(cross(sub(p[1],p[0]),sub(p[2],p[0])));
      for(let i=0;i<l;i++){
        const a=unit(sub(p[(i+l-1)%l],p[i])),b=unit(sub(p[(i+1)%l],p[i]));
        maxCos=Math.max(maxCos,Math.abs(dot(a,b)+Math.cos(2*Math.PI/f.angles[i])));
        assert(dot(cross(b,a),z)>0);
        edges.add(f.v[i]+','+f.v[(i+1)%l]);
      }
      for(const [i,r] of v.entries()) {
        const error=dot(sub(p[0],r),z);
        if(f.v.includes(i))maxPlane=Math.max(maxPlane,Math.abs(error));
        else minSlack=Math.min(minSlack,error);
      }
    }
    assert.equal(edges.size/2,v.length+faces.length-2);
    for(const e of edges)assert(edges.has(e.split(',').reverse().join(',')));
    for(const {site,v:[a,b]} of opened) {
      assert(edges.has(a+','+b));
      const [u,w]=t.edges[site].map(i=>faces.find(f=>f.node===i));
      assert(u.v.includes(a)&&w.v.includes(b)||u.v.includes(b)&&w.v.includes(a));
    }
    assert(maxCos<1e-6&&maxPlane<1e-6&&minSlack>1e-4,'Bad geometry '+n);
    states++;
    if(types[n]!==s)continue;
    const [uid,sector]=data[c.index].info[idx];
    assert(!seen.has(uid));seen.add(uid);
    sectors[sector]=(sectors[sector]||0)+1;all++;
  }
}
assert.equal(all,34324);
console.log({all,states,maxCos,maxPlane,minSlack,sectors});
