// For a fixed cut representative and opening count, order the least masks
// of the stabilizer orbits numerically. Public masks index the 30 host edges.
// IcoRuns stores sparse [prefix, first rank] pairs with unavailable bits
// removed. One lookup enumerates only the suffixes of the required weight.
const IcoRank = (() => {
  'use strict';
  const {labels, edges, group} = IcoData;
  const popcount = m => {
    m -= (m >>> 1) & 0x55555555;
    m = (m & 0x33333333) + ((m >>> 2) & 0x33333333);
    return (((m + (m >>> 4)) & 0x0f0f0f0f) * 0x01010101) >>> 24;
  };
  const bit = e => 1 << edges.indexOf(e);
  const maskOf = sites => sites.reduce((a,e)=>a | bit(e),0);
  const vertex = (g,x) => g[labels.indexOf(x)];
  const data = new WeakMap(), tables = new Map();
  function table(g) {
    if (tables.has(g)) return tables.get(g);
    // Three ten-bit lookups per symmetry, shared between cut patterns.
    const dst = edges.map(e=>bit([...e].map(x=>vertex(g,x)).sort().join('')));
    const t = new Uint32Array(3072);
    for (let i=1;i<1024;i++) {
      const prev = i & (i-1), j = 31-Math.clz32(i & -i);
      t[i] = t[prev] | dst[j];
      t[i+1024] = t[prev+1024] | dst[j+10];
      t[i+2048] = t[prev+2048] | dst[j+20];
    }
    tables.set(g,t);
    return t;
  }
  function info(core) {
    if (data.has(core)) return data.get(core);
    const sites = core.contacts.map(bit);
    const H = group.filter(g=>g!==labels && [...core.cut].every(x=>core.cut.includes(vertex(g,x))));
    const tests = [];
    if (core.rule==='balance') tests.push(maskOf(core.P),maskOf(core.N));
    if (core.rule==='cycles') {
      // An arc belongs to a directed cycle iff its head can reach its tail.
      // This holds for every arc iff each cut has both directions or neither.
      // Complementary cuts are equivalent, so fix node 5 on the far side.
      for (let side=1;side<32;side++) {
        let out=0, into=0;
        edges.forEach((e,i)=>{
          const [u,v] = core.arcs[e];
          if ((side>>u)&1) { if (!((side>>v)&1)) out |= 1<<i; }
          else if ((side>>v)&1) into |= 1<<i;
        });
        tests.push(out,into);
      }
    }
    const d = {sites, available:maskOf(core.contacts), tests, group:H.reverse().map(table)};
    data.set(core,d);
    return d;
  }
  function passes(tests,m) {
    for (let j=0;j<tests.length;j+=2)
      if (!!(m&tests[j]) !== !!(m&tests[j+1])) return false;
    return true;
  }
  function valid(core,m) {
    const d = info(core);
    return Number.isInteger(m) && m>=0 && m<=d.available && !(m & ~d.available) && passes(d.tests,m);
  }
  function canonical(core,m) {
    if (!valid(core,m)) return null;
    const a=m&1023, b=1024+((m>>>10)&1023), c=2048+(m>>>20);
    let best=m;
    for (const t of info(core).group) best=Math.min(best,t[a]|t[b]|t[c]);
    return best;
  }
  function least(H,m) {
    const a=m&1023, b=1024+((m>>>10)&1023), c=2048+(m>>>20);
    for (let j=0;j<H.length;j++) {
      const t=H[j];
      if ((t[a]|t[b]|t[c])<m) return false;
    }
    return true;
  }
  function expand(sites,m) {
    if (sites.length===30) return m;
    let result=0;
    for (;m;m&=m-1) result |= sites[31-Math.clz32(m & -m)];
    return result;
  }
  const suffixes = Array.from({length:17},()=>[]);
  for (let m=0;m<65536;m++) suffixes[popcount(m)].push(m);
  const cache = new Map();
  function bucket(core,r,runs,j) {
    const prefix=runs[j], id=core.cut+'/'+r+'/'+prefix;
    if (cache.has(id)) return cache.get(id);
    const {sites,group:H,tests}=info(core);
    const size=(runs[j+3] ?? core.by_openings[r])-runs[j+1];
    const masks=new Uint32Array(size);
    const upper=expand(sites,prefix<<16), limit=1<<Math.min(sites.length,16);
    let n=0;
    for (const low of suffixes[r-popcount(prefix)]) {
      if (low>=limit) break;
      const m=upper | expand(sites,low);
      if (least(H,m) && passes(tests,m)) masks[n++]=m;
    }
    if (n!==size) throw new Error('Inconsistent opening index for '+id);
    if (cache.size>=48) cache.delete(cache.keys().next().value);
    cache.set(id,masks);
    return masks;
  }
  // index of the last pair with its selected field <= target
  function locate(runs,field,target) {
    let lo=0, hi=runs.length/2;
    while (lo<hi) {
      const mid=(lo+hi)>>>1;
      if (runs[2*mid+field]<=target) lo=mid+1;
      else hi=mid;
    }
    return 2*(lo-1);
  }
  function unrank(core,r,index) {
    if (!Number.isInteger(r) || !Number.isInteger(index) || index<0 || index>=(core.by_openings[r]||0)) return null;
    const runs=IcoRuns[core.cut][r], j=locate(runs,1,index);
    return bucket(core,r,runs,j)[index-runs[j+1]];
  }
  function rank(core,mask) {
    const m=canonical(core,mask);
    if (m===null) return -1;
    const r=popcount(m), sites=info(core).sites;
    let prefix=0;
    for (let j=16;j<sites.length;j++) if (sites[j]&m) prefix |= 1<<(j-16);
    const runs=IcoRuns[core.cut][r], j=locate(runs,0,prefix);
    if (j<0 || runs[j]!==prefix) return -1;
    const offset=bucket(core,r,runs,j).indexOf(m);
    return offset<0 ? -1 : runs[j+1]+offset;
  }
  return {valid,canonical,rank,unrank};
})();
