// Bevel a matching of edges joining pairs of fivefold tips. The two side
// facets of each old edge are symmetric about the new rectangle's normal.
// Their normalized sum is that normal, also for a shifted seam triangle.
const BrGeometry = (() => {
  'use strict';
  function ends(site) {
    const side=Math.floor(site/10), rim=20+5*side;
    return [rim+site%5,site%10<5?30+side:rim+(site+1)%5];
  }

  function surface(core,mask) {
    return bevel(RotGeometry.surface(core,mask),core.bevels,ends);
  }
  function bevel(model,sites,ends) {
    const {faces,tips}=model;
    const tip=new Map(tips.map(t=>[t.node,t.v]));
    const rectangles=[], splitTips=[];
    const split=new Map();
    for(const site of sites) {
      const [A,B]=ends(site), a=tip.get(A), b=tip.get(B);
      const sides=faces.filter(f=>f.v.includes(a) && f.v.includes(b));
      if(sides.length!==2 || split.has(a) || split.has(b)) throw Error('Invalid bevel matching');
      const normal=sides[0].normal.map((x,j)=>x+sides[1].normal[j]);
      const norm=Math.hypot(...normal);
      const x=model.n++, y=model.n++;
      rectangles.push({kind:'rectangle',bevel:site,side:Math.floor(site/10),
        v:[a,b,y,x],normal:normal.map(u=>u/norm)});
      // At each endpoint the four remaining rays split into two pairs.
      // Keep the rays flanking the first side, and move the ones next to
      // the second side to a fresh vertex. The transverse face uses both.
      for(const [v,w,id,node] of [[a,b,x,A],[b,a,y,B]]) {
        const around=new Map();
        for(const {v:ring} of faces) {
          const i=ring.indexOf(v);
          if(i<0) continue;
          const p=ring[(i+ring.length-1)%ring.length], q=ring[(i+1)%ring.length];
          for(const [j,k] of [[p,q],[q,p]]) {
            if(!around.has(j)) around.set(j,[]);
            around.get(j).push(k);
          }
        }
        // Each list was built in face order, matching sides above.
        const [l,r]=around.get(w);
        const far=u=>around.get(u).find(q=>q!==w);
        split.set(v,new Map([[l,v],[far(l),v],[r,id],[far(r),id]]));
        splitTips.push({node,v:[v,id],bevel:site});
      }
    }
    for(const f of faces) {
      const {v}=f;
      f.v=v.flatMap((j,i)=>{
        if(!split.has(j)) return [j];
        const rule=split.get(j), u=rule.get(v[(i+v.length-1)%v.length]), w=rule.get(v[(i+1)%v.length]);
        return u==null?[w]:w==null||u===w?[u]:[u,w];
      });
    }
    faces.push(...rectangles);
    model.tips=tips.filter(t=>!split.has(t.v));
    model.splitTips=splitTips;
    return model;
  }

  function build(core,mask) {
    const shape=surface(core,mask);
    return {...RotGeometry.realize(shape),splitTips:shape.splitTips};
  }
  return {surface,build,ends,bevel};
})();
