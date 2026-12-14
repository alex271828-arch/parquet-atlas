// Each type has one representative. All equivalent labellings point back to
// the same index, while the action on faces preserves the user's orientation.
const Wheels = (() => {
  'use strict';
  const count=m=>{let n=0;for(;m;m&=m-1)n++;return n;};
  const move=(m,g)=>g.reduce((a,j,i)=>a|(((m>>i)&1)<<j),0);
  const bits=(a,m)=>a.filter((_,i)=>m>>i&1);
  const key=(tips,open)=>4096*tips+open;
  // These catalogues use a completed map, restored tips and ordinary contacts.
  const diamonds=typeof DiamondData!=='undefined';
  const one=typeof OneData!=='undefined';
  const paths=typeof PathsData!=='undefined';
  const triangles=typeof TrianglesData!=='undefined';
  const templates=triangles?TrianglesData:paths?PathsData:one?OneData:diamonds?DiamondData:WheelData, types=[null], cores=[];
  for(const [i,t] of templates.entries()) {
    t.number=i+1;
    t.first=types.length;
    t.names=t.edges.map(e=>e.map(n=>t.labels[n]).join(''));
    t.actions=t.group.map(f=>{
      const p=t.nodes.map(v=>t.nodes.indexOf(f[v]));
      return {f,p,e:t.edges.map(([a,b])=>t.edges.findIndex(r=>r.includes(p[a])&&r.includes(p[b])))};
    });
    t.lookup=new Map();
    t.placements=new Map();
    for(const [j,c] of t.cores.entries()){
      c.number=cores.push(c);
      c.index=j;
      c.first=types.length;
      c.blocks=new Map();
      for(const g of t.actions) {
        const tips=move(c.tips,g.p);
        if(!t.placements.has(tips)) t.placements.set(tips,{c,g,options:[]});
      }
      for(const [idx,m] of c.masks.entries()){
        const n=types.length, r=count(m);
        if(!c.blocks.has(r))c.blocks.set(r,[]);
        c.blocks.get(r).push(n);
        let best;
        for(const g of t.actions){
          const tips=move(c.tips,g.p), open=move(m,g.e);
          const k=key(tips,open);
          if(t.lookup.has(k)) {
            if(t.lookup.get(k).n!==n) throw Error('Repeated type in template');
            continue;
          }
          const entry={n,t,c,idx,g,tips,open,r};
          t.lookup.set(k,entry);
          t.placements.get(tips).options.push(entry);
          if(tips===c.tips && (diamonds||one||paths||triangles ? open===m : !best || open<best.open))best=entry;
        }
        types.push(best);
      }
    }
    t.size=types.length-t.first;
    t.allowed=[...t.placements.keys()].reduce((a,b)=>a|b,0);
    t.required=[...t.placements.keys()].reduce((a,b)=>a&b);
  }
  function labelled(n,tips,open){
    const rep=types[n];
    if(!rep || tips==null || open==null)return rep;
    const option=rep.t.lookup.get(key(tips,open));
    return option?.n===n && tips===option.tips && open===option.open?option:rep;
  }
  const available=(t,tips)=>t.edges.reduce((m,[a,b],i)=>m|((tips&(1<<a|1<<b))?0:1<<i),0);
  function rules(s) {
    const edges=s.t.placements.get(s.tips).g.e;
    return {positive:s.c.positive.map(m=>move(m,edges)),pairs:s.c.pairs.map(pair=>pair.map(m=>move(m,edges))),
      alternating:s.c.alternating?.map(m=>move(m,edges))};
  }
  // Give priority to the clicked feature, then preserve all other tips and
  // minimize the number of changed contacts. Ask before extra edits.
  function nearest(s,node,site,choices=null){
    const {t,tips,open}=s;
    const targetTips=node==null?tips:tips^(1<<node), targetOpen=site==null?open:open^(1<<site);
    let choice, best=Infinity;
    for(const [v,{options}] of t.placements){
      if(node==null ? v!==tips : ((v^targetTips)>>node&1)) continue;
      const penalty=16*count(v^targetTips);
      if(penalty>best)continue;
      for(const candidate of options) {
        if(site!=null && (candidate.open^targetOpen)>>site&1) continue;
        const cost=penalty+count(candidate.open^targetOpen);
        if(cost<best){choice=candidate;best=cost;choices?.clear();}
        // Keep one labelled example of each equally close type for the dialog.
        if(choices&&cost===best&&!choices.has(candidate.n))choices.set(candidate.n,candidate);
        if(cost===0)return choice;
      }
    }
    return choice;
  }
  const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
  const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
  const sub=(a,b)=>a.map((x,i)=>x-b[i]);
  const unit=a=>a.map(x=>x/Math.hypot(...a));
  const avg=ps=>[0,1,2].map(i=>ps.reduce((s,p)=>s+p[i],0)/ps.length);
  function mesh(s,data){
    const {t,g,idx,open}=s;
    const {basis,weights,sites,tips:markers,faces:rings}=data[s.c.index];
    const raw=weights.length?basis[0].map((_,i)=>weights[idx].reduce((a,b,j)=>a+b*basis[j][i],0)):basis[idx];
    const ids=Array.from({length:raw.length/3},(_,i)=>i);
    const opened=[];
    for(const [e,a,b] of sites){
      const site=g.e[e];
      if(open>>site&1)opened.push({site,v:[a,b]});
      else ids[b]=a;
    }
    const unique=[...new Set(ids)];
    const vi=ids.map(i=>unique.indexOf(i));
    let vertices=unique.map(i=>raw.slice(3*i,3*i+3));
    for(const edge of opened)edge.v=edge.v.map(i=>vi[i]);
    const tips=markers.map(([f,i])=>({v:vi[i],node:t.nodes.indexOf(g.f[f])}));
    const faces=rings.map(([orig,ring,word])=>{
      const f=g.f[orig], node=t.nodes.indexOf(f), v=[], angles=[];
      for(const [i,p] of ring.entries()){
        const j=vi[p];
        if(j===vi[ring[(i+ring.length-1)%ring.length]])continue;
        v.push(j);
        angles.push(j===vi[ring[(i+1)%ring.length]]?3:word[i]);
      }
      return {v,angles,templateFace:f,node:node<0?null:node};
    });
    // Use corresponding pentagons and tips to keep orientation stable.
    const center=avg(vertices);
    const landmarks=t.nodes.map((_,i)=>{
      const tip=tips.find(m=>m.node===i);
      return tip?vertices[tip.v]:avg(faces.find(f=>f.node===i).v.map(j=>vertices[j]));
    });
    let x,y,z;
    if(triangles){
      // Keep A to the left of B and C above AB, including after any tip edit.
      const [a,b,c]=landmarks;
      x=unit(sub(b,a));
      y=unit(cross(sub(c,a),x));
      z=cross(x,y);
      if(dot(y,sub(avg([a,b,c]),center))>0)y=y.map(v=>-v);
    }else if(paths){
      // Present the first contact face-on, with A on the left. Both
      // landmarks survive even if either pentagon turns into a tip.
      const [a,b]=landmarks;
      x=unit(sub(b,a));
      z=unit(cross(sub(avg([a,b]),center),x));
      y=cross(z,x);
    }else if(one){
      // Look at the nine-face patch with A left of C and D above B.
      const [a,b,c,d]=landmarks;
      x=unit(sub(c,a));
      y=unit(cross(sub(d,b),x));
      z=cross(x,y);
      if(dot(y,sub(avg([a,b,c,d]),center))>0)y=y.map(v=>-v);
    }else if(diamonds){
      const pair=i=>avg([landmarks[i],landmarks[i+4]]);
      z=unit(sub(avg(landmarks.slice(0,4)),avg(landmarks.slice(4))));
      y=unit(cross(z,sub(pair(2),pair(0))));
      x=cross(y,z);
      if(dot(y,sub(pair(3),pair(1)))<0)y=y.map(a=>-a);
    }else{
      const rim=landmarks.slice(1,6), o=avg(rim);
      z=unit(sub(landmarks[0],o)); x=unit(cross(sub(rim[0],o),z)); y=cross(z,x);
      if(dot(x,sub(rim[1],o))<0) {for(let i=0;i<3;i++)x[i]*=-1;}
    }
    vertices=vertices.map(p=>[x,y,z].map(u=>dot(sub(p,center),u)));
    for(const f of faces){
      const [a,b,d]=f.v.map(i=>vertices[i]);
      if(dot(cross(sub(b,a),sub(d,a)),a)<0){f.v.reverse();f.angles.reverse();}
    }
    return {vertices,faces,tips,opened};
  }
  return {templates,types,cores,count,bits,move,key,available,rules,nearest,labelled,mesh,diamonds,one,paths,triangles};
})();
