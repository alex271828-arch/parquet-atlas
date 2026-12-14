// A type number fixes a representative of S, then |O|, then its orbit
// within the stabilizer of S. A hand-edited placement need not be minimal.
const IcoPatterns = (() => {
  'use strict';
  const {labels,edges,group}=IcoData;
  const bit=e=>1<<edges.indexOf(e);
  const maskOf=sites=>sites.reduce((m,e)=>m|bit(e),0);
  const members=mask=>edges.filter((e,i)=>mask&(1<<i));
  const cores=IcoData.cores.slice().sort((a,b)=>a.cut.length-b.cut.length);
  const byCut=new Map(), placements=new Map();
  let total=0;
  for(const c of cores) {
    c.first=total+1;
    total+=c.types;
    byCut.set(c.cut,c);
  }
  function permute(g,word) {
    return [...word].map(x=>g[labels.indexOf(x)]).sort().join('');
  }
  const move=(g,mask)=>g===labels?mask:maskOf(members(mask).map(e=>permute(g,e)));
  function placement(cut) {
    if(placements.has(cut)) return placements.get(cut);
    // Keep the current labelling on the map after changing a cut. Transport
    // edges and both sign groups by the same symmetry as the vertices.
    const to=group.find(g=>byCut.has(permute(g,cut)));
    const ref=byCut.get(permute(to,cut));
    const from=[...labels].map(i=>labels[to.indexOf(i)]).join('');
    const relocate=list=>list?.map(e=>permute(from,e)).sort();
    const core=to===labels?ref:{...ref,cut,contacts:relocate(ref.contacts),P:relocate(ref.P),N:relocate(ref.N)};
    const result={ref,core,to,from};
    placements.set(cut,result);
    return result;
  }
  const start=(ref,r)=>ref.first+ref.by_openings.slice(0,r).reduce((s,x)=>s+x,0);
  function number(cut,mask) {
    const {ref,to}=placement(cut);
    const p=IcoRank.rank(ref,move(to,mask));
    return p<0?null:start(ref,members(mask).length)+p;
  }
  function lookup(n) {
    const ref=cores.findLast(c=>c.first<=n);
    let i=n-ref.first,r=0;
    while (i>=ref.by_openings[r]) i-=ref.by_openings[r++];
    return {ref,r,i,mask:IcoRank.unrank(ref,r,i)};
  }

  // On a full cut, discard arcs with no return path. This leaves precisely
  // the union of all selected directed cycles, the largest admissible subset.
  function subset(c,mask) {
    if(c.rule==='free' || IcoRank.valid(c,mask)) return mask;
    if(c.rule==='balance') return mask & ~maskOf(c.P.concat(c.N));
    const reach=[1,2,4,8,16,32];
    for (const e of members(mask)) {
      const [u,v]=c.arcs[e];
      reach[u]|=1<<v;
    }
    for(let j=0;j<6;j++) for(let i=0;i<6;i++) if(reach[i]&(1<<j)) reach[i]|=reach[j];
    return maskOf(members(mask).filter(e=>{
      const [u,v]=c.arcs[e];
      return reach[v]&(1<<u);
    }));
  }
  function complete(core,original,draft) {
    const required=draft&~original, forbidden=original&~draft;
    if (!required) return subset(core,draft);
    // Prefer a single companion contact, e.g. the reverse of a lone arc.
    for(const e of core.contacts) {
      const b=bit(e);
      if(!(b&(draft|forbidden)) && IcoRank.valid(core,draft|b)) return draft|b;
    }
    // If the largest permitted subset contains the new openings, greedily
    // remove superfluous additions. A requested closure is never reversed.
    let result=subset(core,maskOf(core.contacts)&~forbidden);
    if ((result&required)!==required) return null;
    for(const e of members(result&~draft).reverse()) {
      const reduced=subset(core,result&~bit(e));
      if((reduced&required)===required) result=reduced;
    }
    return result;
  }
  return {cores,total,placement,move,start,lookup,number,subset,complete,members,bit,maskOf};
})();
