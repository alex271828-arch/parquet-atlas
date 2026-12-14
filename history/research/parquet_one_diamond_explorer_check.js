// Validate exactly the serialized geometry and browser numbering.
const fs=require('fs'), assert=require('node:assert/strict'), vm=require('vm');
const dir=__dirname+'/../output/dodecahedral-explorer/dist/';
const W=vm.runInNewContext(['one-data.js','wheel-index.js'].map(f=>fs.readFileSync(dir+f,'utf8')).join('\n')+'\nWheels;');
const {templates,cores,types,mesh,count,labelled,rules,available}=W;
assert.equal(templates.length,83);
assert.equal(new Set(templates.map(t=>t.id)).size,83);
assert.equal(new Set(templates.map(t=>t.template_id)).size,74);
assert.equal(cores.length,446);
assert.equal(types.length,4186);
for(const [shape,forms,nCores,size,first] of [[4,61,277,2029,1],[5,12,69,1320,2030],
                                          [6,9,93,742,3350],[7,1,7,94,4092]]){
  const list=templates.filter(t=>t.shape===shape);
  assert.equal(list.length,forms);
  assert.equal(list[0].first,first);
  assert.equal(list.reduce((s,t)=>s+t.cores.length,0),nCores);
  assert.equal(list.reduce((s,t)=>s+t.size,0),size);
}
const rows=fs.readFileSync(dir+'one-diamond.csv','utf8').trim().split(/\r?\n/);
assert.equal(rows.length,types.length);
const sub=(a,b)=>a.map((v,j)=>v-b[j]);
const dot=(a,b)=>a.reduce((s,v,i)=>s+b[i]*v,0);
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const unit=a=>a.map(x=>x/Math.hypot(...a));
let maxCos=0,maxPlane=0,minSlack=Infinity,all=0,states=0;
const seen=new Set(),sectors={};
let edits=0,proposals=0,forced=0,restricted=0;
const reachable=new Set(),forcedCores=new Set(),coreIds=new Set();
for(const t of templates) {
  const data=JSON.parse(fs.readFileSync(dir+'one/'+t.number+'.json','utf8'));
  assert.equal(data.length,t.cores.length);
  for(const g of data)coreIds.add(g.id);
  assert.equal(t.full_only,[6,15,19,76].includes(t.number));
  const mask=str=>[...str].reduce((m,c)=>m|(1<<t.labels.indexOf(c)),0);
  const maxima=t.maximal.map(mask);
  for(let m=0;m<1<<t.labels.length;m++){
    const valid=t.full_only?m===mask(t.eligible):maxima.some(a=>(m&~a)===0);
    assert.equal(t.placements.has(m),valid,'Tip rules on form '+t.number+' mask '+m);
  }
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
    const {positive,pairs,alternating}=rules({t,c,tips});
    if(alternating){
      const [l,r]=alternating;
      assert.equal(l&r,0);
      assert.equal((l|r)&~a,0);
      if(positive.length)assert.equal(positive[0],l);
      else assert.deepEqual(pairs[0],alternating);
    }else assert.equal(positive.length+pairs.length,0);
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
      // Compare the complete result set against all legal labelled states in
      // this form, ranking by changed tips and then changed contacts.
      let best=Infinity;
      const cost=q=>(1+t.edges.length)*count(q.tips^want)+count(q.open^change);
      const ids=new Set();
      for(const q of t.lookup.values()){
        if(site!==null?(q.tips!==tips||((q.open^change)>>site&1)):((q.tips^want)>>node&1))continue;
        const distance=cost(q);
        if(distance<best){best=distance;ids.clear();}
        if(distance===best)ids.add(q.n);
      }
      assert.deepEqual(new Set(choices.keys()),ids);
      if(!first){
        assert(site!==null && (open>>site&1));
        assert(rules(s).positive.includes(1<<site));
        forcedCores.add(c.number);
        forced++;
        return;
      }
      if(exact)assert.equal(first,exact);
      else proposals++;
      if(first.tips!==want){
        assert(node!==null && !t.placements.has(want));
        restricted++;
      }
      for(const [id,next] of choices){
        assert.equal(cost(next),best);
        assert.equal(next.n,id);
        if(site!==null){
          assert.equal(next.tips,want);
          assert.equal((next.open^change)&(1<<site),0);
        }else assert.equal((next.tips^want)&(1<<node),0);
      }
      edits++;
    }
    for(const i of t.edges.keys())if(available(t,tips)>>i&1)edit(null,i);
    for(const i of t.nodes.keys())if((t.allowed&~t.required)>>i&1)edit(i,null);
    assert.equal(labelled(n,tips,open),s);assert.equal(types[n].c,c);
    assert.equal(types[n].idx,idx);
    const {vertices:v,faces,opened,tips:marks}=mesh(s,data);
    assert.equal(faces.length,t.faces.length-count(tips));
    assert.equal(new Set(faces.map(f=>f.templateFace)).size,faces.length);
    assert.equal(opened.length,count(open));
    assert.equal(marks.length,count(tips));
    assert.equal(opened.reduce((m,e)=>m|(1<<e.site),0),open);
    assert.equal(marks.reduce((m,x)=>m|(1<<x.node),0),tips);
    for(const tip of marks){
      const around=faces.filter(f=>f.v.includes(tip.v));
      assert.equal(around.length,5);
      assert(around.every(f=>f.angles[f.v.indexOf(tip.v)]===3));
    }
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
    const row = [n,t.shape,t.template,t.number,c.number,W.bits([...t.labels],tips).sort().join(''),W.bits(t.names,open).sort().join(' ')].join(',');
    assert.equal(rows[n],row);
    const [uid,sector]=data[c.index].info[idx];
    assert(!seen.has(uid));seen.add(uid);
    sectors[sector]=(sectors[sector]||0)+1;all++;
  }
}
assert.equal(all,4185);
assert.equal(seen.size,all);
assert.equal(coreIds.size,446);
assert.equal(reachable.size,all);
assert.equal(states,5446);
assert.equal(forcedCores.size,15);
assert(restricted>0);
assert.deepEqual(sectors,{B:4028,Z:117,C4:3,C10:12,C6:24,C5:1});
console.log({all,states,edits,proposals,restricted,forced,maxCos,maxPlane,minSlack,sectors});
