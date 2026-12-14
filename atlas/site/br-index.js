// Each row is a matching orbit on an unlabelled paired-rotunda parent.
// Its stabilizer, including reflections and cap exchanges, acts on openings.
const BrIndex = (() => {
  'use strict';
  const { joins, move, masks }=RotIndex;
  const cells=Array.from({length:9},(_,id)=>({
    id, row:Math.floor(id/3), b:1+Math.floor(id/3), p:id%3, list:[], total:0
  }));
  const key=(join,R,match)=>join+'/'+R.slice().sort().join(',')+'/'+match;
  const lookup=new Map(), cores=[];
  for (const [parent,bevels,pairs,hist,uid] of BrData) {
    const base=RotIndex.cores[parent];
    const matchMask=bevels.reduce((m,x)=>m|(1<<x),0);
    const group=base.group.filter(g=>move(matchMask,g)===matchMask);
    const b=bevels.length, p=base.R.filter(i=>i>=30).length;
    const cell=cells[3*(b-1)+p];
    const counts=base.counts.map((_,i)=>hist[i]||0);
    const total=counts.reduce((a,n)=>a+n,0);
    const core={...base,id:'b'+lookup.size,parent,bevels,matchMask,uid,group,symmetry:group.length,
      b,p,cell:cell.id,pairs,counts,total};
    cell.list.push(core);
    cell.total+=total;
    lookup.set(key(core.join,core.R,matchMask),core);
  }
  let total=0;
  for (const cell of cells) {
    cell.base=total;
    for (const core of cell.list) {
      core.start=total+1;
      core.number=cores.length+1;
      cores.push(core);
      total+=core.total;
    }
  }
  function type(n) {
    if (!Number.isInteger(n) || n<1 || n>total) return null;
    let lo=0, hi=cores.length;
    while (lo+1<hi) {
      const mid=(lo+hi)>>>1;
      if (n<cores[mid].start) hi=mid;
      else lo=mid;
    }
    const core=cores[lo];
    return {core,mask:masks(core)[n-core.start]};
  }
  // Relabel a map edit under the symmetry of its seam, transporting both
  // the matching and the open contacts by the very same permutation.
  function locate(join,R,matchMask,openingMask) {
    for (const g of joins[join].cores[0].group) {
      const core=lookup.get(key(join,R.map(v=>g[v]),move(matchMask,g)));
      if (core) return {core,mask:move(openingMask,g)&core.available,permutation:g};
    }
    return null;
  }
  return {cells,cores,total,type,locate};
})();
