// Validate exactly the serialized geometry and browser numbering.
const fs=require('fs'), assert=require('node:assert/strict'), vm=require('vm');
const dir=__dirname+'/../output/dodecahedral-explorer/dist/';
const W=vm.runInNewContext(['diamond-data.js','wheel-index.js'].map(f=>fs.readFileSync(dir+f,'utf8')).join('\n')+'\nWheels;');
const {templates,cores,types,mesh,count,labelled,rules,available}=W;
assert.equal(templates.length,11);
assert.equal(templates[10].first,13053);
assert.equal(cores.length,156);assert.equal(types.length,13385);
const rows=fs.readFileSync(dir+'two-diamonds.csv','utf8').trim().split(/\r?\n/);
const sub=(a,b)=>a.map((v,j)=>v-b[j]);
const dot=(a,b)=>a.reduce((s,v,i)=>s+b[i]*v,0);
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const unit=a=>a.map(x=>x/Math.hypot(...a));
let maxCos=0,maxPlane=0,minSlack=Infinity,all=0,states=0;
const seen=new Set(),sectors={};
let edits=0,proposals=0;
const reachable=new Set();
for(const t of templates) {
  const data=JSON.parse(fs.readFileSync(dir+'diamonds/'+t.number+'.json','utf8'));
  assert.equal(data.length,t.cores.length);
  for(const [tips,{c,g}] of t.placements){
    for(const [r,block] of c.blocks)for(const n of block){
      const open=W.move(types[n].open,g.e);
      const s=labelled(n,tips,open);
      assert.equal(s.n,n);
      assert.equal(s.tips,tips);
      assert.equal(s.open,open);
      assert.equal(count(open),r);
      reachable.add(n);
    }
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
    function edit(node,site) {
      const choices=new Map(),first=W.nearest(s,node,site,choices);
      const want=tips^(node===null?0:1<<node),change=open^(site===null?0:1<<site);
      const exact=t.lookup.get(W.key(want,change));
      assert.equal(first,choices.values().next().value);
      assert(first);
      if(exact)assert.equal(first,exact);
      else proposals++;
      for(const [id,next] of choices){
        assert.equal(next.tips,want);
        assert.equal(next.n,id);
        assert.equal(count(change^next.open),count(change^first.open));
        if(site!==null)assert.equal((next.open^change)&(1<<site),0);
      }
      edits++;
    }
    for(const i of t.edges.keys())if(available(t,tips)>>i&1)edit(null,i);
    for(const i of t.nodes.keys())if(t.allowed>>i&1)edit(i,null);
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
    const row = [n,t.word,W.bits([...t.labels],tips).sort().join(''),W.bits(t.names,open).sort().join(' ')].join(',');
    assert.equal(rows[n],row);
    const [uid,sector]=data[c.index].info[idx];
    assert(!seen.has(uid));seen.add(uid);
    sectors[sector]=(sectors[sector]||0)+1;all++;
  }
}
assert.equal(all,13384);
assert.equal(reachable.size,all);
assert.equal(states,19737);
assert.deepEqual(sectors,{B:13253,Z:131});
console.log({all,states,edits,proposals,maxCos,maxPlane,minSlack,sectors});
