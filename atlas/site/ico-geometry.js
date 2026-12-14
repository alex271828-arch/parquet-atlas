// Outward normal fan and angle-labelled map of a midpoint cut. An oriented
// host edge u -> v has an endpoint on u's panel or at its uncut vertex.
const IcoGeometry = (() => {
  'use strict';
  const phi=(1+Math.sqrt(5))/2;
  const points=[];
  for (const y of [1,-1]) for (const z of [phi,-phi]) {
    const p=[0,y/2,z/2];
    for (let i=0;i<3;i++) points.push(p.slice(i).concat(p.slice(0,i)));
  }
  const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
  const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
  const add=(a,b,t=1)=>[a[0]+t*b[0],a[1]+t*b[1],a[2]+t*b[2]];
  const unit=p=>p.map(x=>x/Math.sqrt(dot(p,p)));
  const indices=word=>Array.from(word,c=>IcoData.labels.indexOf(c));
  const edges=IcoData.edges.map(indices);
  const next=points.map(()=>new Map());
  const triangles=IcoData.faces.map(triangle=>{
    const corners=indices(triangle), [p,q,r]=corners.map(i=>points[i]);
    if (dot(p,cross(q,r))<0) corners.reverse();
    corners.forEach((u,i)=>next[u].set(corners[(i+1)%3],corners[(i+2)%3]));
    return {triangle,corners,normal:unit(add(p,add(q,r)))};
  });
  const links=next.map(cycle=>{
    const ring=[cycle.keys().next().value];
    while (ring.length<5) ring.push(cycle.get(ring[ring.length-1]));
    return ring;
  });

  function surface(core,mask) {
    const cut=new Set(indices(core.cut)), tips=[], opened=[], faces=[];
    const end=points.map(()=>[]), apex=[];
    let n=0;
    for (let u=0;u<12;u++) if (!cut.has(u)) {
      apex[u]=n++;
      tips.push({node:u,v:apex[u]});
    }
    edges.forEach(([u,v],site)=>{
      const shared=cut.has(u) && cut.has(v);
      end[u][v]=cut.has(u)?n++:apex[u];
      if (shared && !(mask & (1<<site))) end[v][u]=end[u][v];
      else end[v][u]=cut.has(v)?n++:apex[v];
      if (shared && (mask & (1<<site))) opened.push({site,v:[end[u][v],end[v][u]]});
    });
    for (const u of cut) {
      faces.push({kind:'panel',node:u,v:links[u].map(v=>end[u][v]),normal:unit(points[u])});
    }
    for (const {triangle,corners,normal} of triangles) {
      // Walking round a host triangle, repeated endpoints at uncut corners
      // and closed contacts collapse to a single corner.
      const v=[];
      corners.forEach((a,i)=>{
        const b=corners[(i+1)%3];
        for (const x of [end[a][b],end[b][a]]) if (x!==v[v.length-1]) v.push(x);
      });
      if (v[0]===v[v.length-1]) v.pop();
      faces.push({kind:'facet',triangle,v,normal:normal.slice()});
    }
    if (mask) return {faces,opened,tips,n};

    // With every contact closed, retain the actual geometry of the unit
    // icosahedron. The only new vertices are its edge midpoints. A corner
    // of a remnant is obtuse precisely at a midpoint cut from one end.
    const vertices=Array(n), angle=Array(n).fill(3);
    for (const {node,v} of tips) vertices[v]=points[node].slice();
    for (const [u,v] of edges) {
      if (!cut.has(u) && !cut.has(v)) continue;
      const i=cut.has(u)?end[u][v]:end[v][u];
      vertices[i]=add(points[u],points[v]).map(x=>x/2);
      if (end[u][v]!==end[v][u]) angle[i]=6;
    }
    for (const f of faces) f.angles=f.v.map(i=>f.kind==='panel'?5:angle[i]);
    return {vertices,faces,opened,tips};
  }

  function build(core,mask) {
    const map=surface(core,mask);
    return mask?RotGeometry.realize(map):map;
  }
  return {build,points,surface};
})();
