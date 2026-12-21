// Contract omitted walls in the dual graph, then integrate primal edges.
// Singletons with exceptional words use the transported parquet certificates.
(() => {
  'use strict';
  const plus=(p,q)=>[p[0]+q[0],p[1]+q[1],p[2]+q[2]];
  const scale=(v,s)=>[s*v[0],s*v[1],s*v[2]];
  const diff=(p,q)=>[p[0]-q[0],p[1]-q[1],p[2]-q[2]];
  const norm=v=>Math.hypot(...v);
  const unit=v=>scale(v,1/(norm(v)||1));
  const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
  const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
  const mean=vs=>scale(vs.reduce(plus,[0,0,0]),1/vs.length);
  const rotate=(mat,p)=>mat.map(v=>dot(v,p));
  const blend=(a,b,t)=>plus(scale(a,1-t),scale(b,t));
  const clamp=(x,a,b)=>Math.min(b,Math.max(a,x));
  function angleFrame(z,x0) {
    z=unit(z);
    if(norm(cross(z,x0))<1e-5) x0=Math.abs(z[1])>.8?[1,0,0]:[0,1,0];
    const y=unit(cross(z,x0));
    return [cross(y,z),y,z];
  }
  function spin(m,u,v) {
    const z=plus(scale(m[2],Math.cos(u)),scale(m[0],-Math.sin(u)));
    return angleFrame(plus(scale(z,Math.cos(v)),scale(m[1],-Math.sin(v))),plus(scale(m[0],Math.cos(u)),scale(m[2],Math.sin(u))));
  }
  // Terminals of a packet are the sectors it bisects on the old fan.
  // Its intermediate nodes can include straight passages, a transverse
  // intersection with a core wall, or the centre of a truncation.
  function siteInfo(host,packet) {
    const incidence=new Map();
    for(const e of packet) {
      const [a,b]=host.edges[e];
      if(!incidence.has(a))incidence.set(a,[]);
      if(!incidence.has(b))incidence.set(b,[]);
      incidence.get(a).push(b);
      incidence.get(b).push(a);
    }
    const ports=[],inner=[];
    let hub;
    for(const [a,neighbors] of incidence) {
      if(neighbors.length===1)ports.push([a,neighbors[0]]);
      else inner.push(a);
      if(neighbors.length>=3)hub=a;
    }
    const center=hub!=null?host.normals[hub]:unit(mean(ports.map(([i])=>host.normals[i])));
    return {ports,inner,center};
  }
  function center(host,packet) {return siteInfo(host,packet).center;}
  function lookAt(host,place,mask) {
    let pts=Object.entries(place.extra).filter(([i])=>!mask||(mask&(1<<i))).map(([,p])=>center(host,p));
    if(pts.length===0) return spin([[1,0,0],[0,1,0],[0,0,1]],-.41,.32);
    let z=mean(pts);
    if(norm(z)<.08) z=pts[0];
    let u=pts.length>1?diff(pts[1],pts[0]):[1,.15,0];
    return spin(angleFrame(z,u),.105,-.17);
  }
  function make(h,p,m,valid) {
    const {normals,edges,faces}=h;
    const sites=edges.map(()=>-2), active=p.base.slice();
    for(const e of active) sites[e]=-1;
    const centers={},details={};
    const baseDegree=normals.map(()=>0), addedBy=normals.map(()=>0);
    for(const e of active) {
      const [a,b]=edges[e];
      baseDegree[a]++;baseDegree[b]++;
    }
    for(const [k,packet] of Object.entries(p.extra)) {
      const detail=details[k]=siteInfo(h,packet);
      centers[k]=detail.center;
      for(const i of detail.inner)addedBy[i]|=1<<k;
      for(const e of packet) {
        sites[e]=+k;
        if(m&(1<<k))active.push(e);
      }
    }
    // Both axes through a square share a centre. Keep their number badges
    // on distinct arms while keeping the camera pointed at the true centre.
    for(const [k,{ports,inner,center}] of Object.entries(details)) {
      if(inner.some(i=>addedBy[i] & ~(1<<k))) {
        centers[k]=unit(blend(center,normals[ports[0][0]],.48));
      }
    }
    const keep=new Set(active),degree=normals.map(()=>0);
    const count=1+Math.max(...edges.flatMap(e=>e.slice(2)));
    const parent=Array.from({length:count},(_,i)=>i);
    function root(i){while(parent[i]!==i){parent[i]=parent[parent[i]];i=parent[i];}return i;}
    edges.forEach(([a,b,u,v],i)=>{
      if(keep.has(i)){degree[a]++;degree[b]++;}
      else parent[root(u)]=root(v);
    });
    const reps=[...new Set(parent.map((_,i)=>root(i)))];
    const id=parent.map((_,i)=>reps.indexOf(root(i)));
    const lines=new Map(),link=[];
    for(const e of active) {
      const [a,b,u,v]=edges[e],j=id[u],k=id[v];
      const key=Math.min(j,k)*count+Math.max(j,k);
      if(!lines.has(key)) lines.set(key,{key,u:j,v:k,site:sites[e],nodes:[],arcs:[]});
      const l=lines.get(key);
      for(const i of [a,b]) if(degree[i]>=3) l.nodes.push(i);
      l.arcs.push(e); link[e]=key;
    }
    const facets=[];
    for(const [i,face] of faces.entries()) if(degree[i]>=3) {
      const vs=[...new Set(face.map(c=>id[c]))];
      if(vs.length!==degree[i]) throw new Error('Facet mismatch');
      // A node already there on the core stays a regular face. A single
      // diagonal can be straight through the eventual centre of a cross.
      const restored=baseDegree[i]<3 ? addedBy[i]&m : 0;
      facets.push({i,vs,restored});
    }
    if (reps.length+facets.length!==lines.size+2) throw new Error('Inconsistent fan incidence');
    const model={centers,details,active,keep,sites,m,degree,id,lines,facets,link,valid,stats:[reps.length,lines.size,facets.length]};
    if(!valid) return model;
    let lengths;
    if(p.weights) {
      lengths=edges.map(()=>0);
      p.base.forEach((i,k)=>lengths[i]=p.weights[k]);
    } else lengths=window.PPMetrics.solve(normals,edges,active);
    const adj=reps.map(()=>[]);
    for(const e of active) {
      const [a,b,u,v]=edges[e],x=id[u],y=id[v];
      if(!(lengths[e]>0)) throw new Error('Expected a positive edge');
      const d=scale(unit(cross(normals[a],normals[b])),lengths[e]);
      adj[x].push([y,d]);adj[y].push([x,scale(d,-1)]);
    }
    const pts=[[0,0,0]],order=[0];
    let error=0;
    for(const i of order) for(const [j,d] of adj[i]) {
      const q=plus(pts[i],d);
      if(!pts[j]) {pts[j]=q;order.push(j);}
      else error=Math.max(error,norm(diff(pts[j],q)));
    }
    const centerOfMass=mean(pts);
    const size=Math.max(...pts.map(q=>norm(diff(q,centerOfMass))));
    if(error>1e-6*size||order.length!==reps.length) throw new Error('The polyhedron did not close.');
    const sign=dot(diff(pts[facets[0].vs[0]],centerOfMass),normals[facets[0].i])<0?-1:1;
    model.xyz=pts.map(q=>scale(diff(q,centerOfMass),sign/size));
    model.error=error/size;
    return model;
  }
  window.Geometry={plus,scale,diff,norm,unit,dot,cross,mean,rotate,blend,clamp,angleFrame,spin,center,lookAt,make};
})();
