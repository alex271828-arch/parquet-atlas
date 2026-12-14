// Paired rotundas. Bits 0..4 are the upper spokes, 5..9 the upper rim
// contacts i to i+1. Add 10 for the lower cap. Panels are 20..24 (upper),
// 25..29 (lower), 30 (upper pole), 31 (lower pole).
const RotIndex = (() => {
  'use strict';
  const joins = RotData.joins.map(([kind,word,shifts],id) => ({id,kind,word,shifts,cores:[],total:0}));
  const cores = RotData.rows.map(([join,R,available,pairs,ids,numbers],id) => {
    const parent = joins[join];
    const {kind,word,shifts} = parent;
    const S = shifts.filter(i => !R.includes(i));
    const sites = Array.from({length:20},(_,i)=>i).filter(i=>available & (1<<i));
    const counts = Array.from({length:21},(_,i)=>numbers[i] || 0);
    const total = counts.reduce((s,n)=>s+n,0);
    const group = ids.map(i=>RotData.group[i]);
    const core = {id,join,kind,word,R,S,sites,available,pairs,counts,total,group,symmetry:group.length};
    parent.cores.push(core);
    parent.total += total;
    return core;
  });

  // Pair sides are contact masks, or -1 when already hit by an ordinary
  // shift. Admissibility means hitting either both sides or neither.
  function valid(core, mask) {
    if (!Number.isInteger(mask) || mask<0 || mask>core.available || (mask & ~core.available)) return false;
    for (const [a,b] of core.pairs) {
      if ((a===-1 || !!(a&mask)) !== (b===-1 || !!(b&mask))) return false;
    }
    return true;
  }

  // Largest valid subset of a proposed opening pattern. Once a side is
  // empty it stays empty under further closures, forcing the other side to
  // empty too. A permanent shift (-1) cannot be removed this way.
  function closedSubset(core, mask) {
    let previous;
    do {
      previous=mask;
      for (const [a,b] of core.pairs) {
        const left=a===-1 || !!(a&mask), right=b===-1 || !!(b&mask);
        if (left===right) continue;
        const remove=left?a:b;
        if (remove===-1) return null;
        mask &= ~remove;
      }
    } while (previous!==mask);
    return mask;
  }

  function move(mask,g) {
    let result = 0;
    for (;mask;mask &= mask-1) result |= 1 << g[31 - Math.clz32(mask & -mask)];
    return result;
  }

  function canonical(core,mask) {
    if (!valid(core,mask)) return null;
    let best = mask;
    for (let i=1;i<core.group.length;i++) best = Math.min(best,move(mask,core.group[i]));
    return best;
  }

  function popcount(m) {
    m -= (m>>>1) & 0x55555555;
    m = (m&0x33333333) + ((m>>>2)&0x33333333);
    return (((m+(m>>>4))&0x0f0f0f0f) * 0x01010101) >>> 24;
  }

  const tables = new Map();
  function lookup(g) {
    if (!tables.has(g)) {
      const table = new Uint32Array(2048);
      for (let m=1;m<1024;m++) {
        table[m]=move(m,g);
        table[1024+m]=move(m<<10,g);
      }
      tables.set(g,table);
    }
    return tables.get(g);
  }

  // Keep only a few recent cores. Numeric subset iteration and 21 write
  // pointers give increasing popcount, then numeric order, without sorting.
  const recent = new Map();
  function masks(core) {
    const hit = recent.get(core.id);
    if (hit) {
      recent.delete(core.id);
      recent.set(core.id,hit);
      return hit;
    }
    const out = new Uint32Array(core.total), pos = new Uint32Array(21);
    for (let k=1;k<21;k++) pos[k]=pos[k-1]+core.counts[k-1];
    const sym = core.group.slice(1).map(lookup);
    const tests = Int32Array.from(core.pairs.flat(), x=>x===-1 ? 1<<20 : x);
    const E = core.available;
    let m=0;
    subsets: do {
      const low=m&1023, high=1024+(m>>>10);
      for (let t=0;t<sym.length;t++) {
        const table=sym[t];
        if ((table[low] | table[high]) < m) continue subsets;
      }
      const bits = m | (1<<20);
      for (let i=0;i<tests.length;i+=2) {
        if (!(bits&tests[i]) !== !(bits&tests[i+1])) continue subsets;
      }
      out[pos[popcount(m)]++] = m;
    } while ((m=(m-E)&E) !== 0);
    let size=0;
    for (let k=0;k<21;k++) {
      size+=core.counts[k];
      if (pos[k]!==size) throw new Error('Orbit counts disagree on rotunda core '+core.id);
    }
    if (recent.size>=5) recent.delete(recent.keys().next().value);
    recent.set(core.id,out);
    return out;
  }

  // Position of a labelled opening in the core's canonical ordering.
  function rank(core,mask) {
    const m=canonical(core,mask);
    if (m===null) return -1;
    const entries=masks(core), k=popcount(m);
    let lo=0;
    for (let i=0;i<k;i++) lo+=core.counts[i];
    let hi=lo+core.counts[k];
    while (lo<hi) {
      const mid=(lo+hi)>>>1;
      if (entries[mid]<m) lo=mid+1;
      else hi=mid;
    }
    return entries[lo]===m ? lo : -1;
  }

  // Arbitrary labelled restorations and shifts may be transported to the
  // published representative. The returned permutation sends the original
  // wheel labels and mask to the canonical labels and mask.
  const key = (kind,R,S) => kind+'/'+R.slice().sort().join(',')+'/'+S.slice().sort().join(',');
  const byKey = new Map(cores.map(c=>[key(c.kind,c.R,c.S),c]));
  const groups = new Map();
  for (const j of joins) if (!groups.has(j.kind)) groups.set(j.kind,j.cores[0].group);
  function locate(kind,R,S,mask) {
    if (!Number.isInteger(mask) || mask<0 || mask>=1<<20 || !groups.has(kind)) return null;
    if (![...R,...S].every(i=>Number.isInteger(i)&&i>=20&&i<32)) return null;
    let best=null;
    for (const g of groups.get(kind)) {
      const core=byKey.get(key(kind,R.map(i=>g[i]),S.map(i=>g[i])));
      if (!core) continue;
      const m=move(mask,g);
      if (!valid(core,m)) return null;
      if (best===null || m<best.mask) best={core,mask:m,permutation:g};
    }
    return best;
  }
  return {cores,joins,masks,rank,canonical,valid,closedSubset,locate,move,popcount};
})();
