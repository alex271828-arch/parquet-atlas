// Each orbit is minimized in three stages, S then M then O. Contact and
// bevel bits refer to the same 30 host edges, including after map edits.
const BiIndex = (() => {
  'use strict';
  const {labels,edges,group}=IcoData;
  const edgeBits=new Map(edges.map((e,i)=>[e,1<<i]));
  const bit=e=>edgeBits.get(e) || 0;
  const maskOf=sites=>sites.reduce((m,e)=>m|bit(e),0);
  const members=m=>edges.filter((_,i)=>m&(1<<i));
  function popcount(m) {
    m-=(m>>>1)&0x55555555;
    m=(m&0x33333333)+((m>>>2)&0x33333333);
    return (((m+(m>>>4))&0x0f0f0f0f)*0x01010101)>>>24;
  }
  const permute=(g,word)=>[...word].map(x=>g[labels.indexOf(x)]).sort().join('');
  const tables=new Map();
  // Each ten-bit block permutes independently. Reuse the tables across
  // all cores so canonicalizing an opening takes three reads per symmetry.
  function table(g) {
    if (tables.has(g)) return tables.get(g);
    const dst=edges.map(e=>bit(permute(g,e)));
    const t=new Uint32Array(3072);
    for (let i=1;i<1024;i++) {
      const prev=i&(i-1), j=31-Math.clz32(i&-i);
      for (let k=0;k<3;k++) t[1024*k+i]=t[1024*k+prev]|dst[10*k+j];
    }
    tables.set(g,t);
    return t;
  }
  function move(g,m) {
    if (g===labels) return m;
    const t=table(g);
    return t[m&1023]|t[1024+((m>>>10)&1023)]|t[2048+(m>>>20)];
  }
  const byCut=new Map(IcoData.cores.map(c=>[c.cut,c.contacts]));
  const key=(s,m)=>s+'/'+m;
  const byCore=new Map();
  const metadata=new WeakMap();
  function info(c) {
    if (!metadata.has(c)) metadata.set(c,{
      available:maskOf(c.contacts),p:maskOf(c.P),n:maskOf(c.N),match:maskOf(c.bevels)
    });
    return metadata.get(c);
  }
  let total=0;
  const cores=BiData.rows.map(([cut,m,p,n,stabilizer,by_openings,core,sector,pass_B],id)=>{
    const first=total+1, types=by_openings.reduce((a,b)=>a+b,0);
    total+=types;
    const ref={cut,bevels:members(m),contacts:byCut.get(cut),by_openings,types,
      rule:n?'balance':p?'required':'free',P:members(p),N:members(n),stabilizer,
      first,number:id+1,core,parent:BiData.parents[cut],in_pass_B_branch:sector===null,
      sector,pass_B,later:types-pass_B};
    byCore.set(key(cut,m),ref);
    return ref;
  });
  function stabilizers(core) {
    const data=info(core);
    if (!data.H) {
      const H=group.filter(g=>g!==labels && permute(g,core.cut)===core.cut &&
        move(g,data.match)===data.match);
      if (H.length+1!==core.stabilizer) throw Error('Wrong stabilizer at core '+core.number);
      data.H=H.map(table);
    }
    return data.H;
  }

  // A map edit may use any labels. Transport both markings simultaneously
  // to the registered core, then carry its rule back to the edited diagram.
  const placements=new Map();
  function placement(cut,bevels) {
    if (typeof cut!=='string' || !Array.isArray(bevels) || !bevels.length) return null;
    if (new Set(cut).size!==cut.length || ![...cut].every(x=>labels.includes(x))) return null;
    cut=[...cut].sort().join('');
    const m=maskOf(bevels);
    if (popcount(m)!==bevels.length) return null;
    const k=key(cut,m);
    if (placements.has(k)) return placements.get(k);
    let result=null;
    for (const to of group) {
      const ref=byCore.get(key(permute(to,cut),move(to,m)));
      if (!ref) continue;
      const from=[...labels].map(x=>labels[to.indexOf(x)]).join('');
      const back=list=>list.map(e=>permute(from,e)).sort();
      const core=to===labels?ref:{...ref,cut,bevels:members(m),
        contacts:back(ref.contacts),P:back(ref.P),N:back(ref.N)};
      result={ref,core,to,from};
      break;
    }
    if (placements.size>=1024) placements.delete(placements.keys().next().value);
    placements.set(k,result);
    return result;
  }

  // The three rules are encoded by two masks. A missing positive side is
  // free, a single positive side is compulsory, two sides must agree.
  function passes(p,n,m) {
    return !p || (n ? !!(m&p)===!!(m&n) : !!(m&p));
  }
  function valid(core,m) {
    const {available,p,n}=info(core);
    return Number.isInteger(m) && m>=0 && m<=available && !(m&~available) && passes(p,n,m);
  }
  function canonical(ref,m) {
    if (!valid(ref,m)) return null;
    const a=m&1023,b=1024+((m>>>10)&1023),c=2048+(m>>>20);
    let best=m;
    for (const t of stabilizers(ref)) best=Math.min(best,t[a]|t[b]|t[c]);
    return best;
  }
  function start(ref,r) {
    let first=ref.first;
    for (let j=0;j<r;j++) first+=ref.by_openings[j];
    return first;
  }
  // Enumerate submasks in increasing numeric order. Each weight has a
  // disjoint interval sized by its independently computed Burnside count.
  const recent=new Map();
  function masks(ref) {
    const cached=recent.get(ref);
    if (cached) {
      recent.delete(ref);
      recent.set(ref,cached);
      return cached;
    }
    const {available,p,n}=info(ref), H=stabilizers(ref);
    const out=new Uint32Array(ref.types), next=new Uint32Array(ref.by_openings.length);
    for (let j=1;j<next.length;j++) next[j]=next[j-1]+ref.by_openings[j-1];
    let m=0;
    candidates: do {
      if (!passes(p,n,m)) continue;
      const a=m&1023,b=1024+((m>>>10)&1023),c=2048+(m>>>20);
      for (let j=0;j<H.length;j++) {
        const t=H[j];
        if ((t[a]|t[b]|t[c])<m) continue candidates;
      }
      out[next[popcount(m)]++]=m;
    } while ((m=(m-available)&available)!==0);
    let count=0;
    for (let j=0;j<next.length;j++) {
      count+=ref.by_openings[j];
      if (next[j]!==count) throw Error('Wrong orbit count at core '+ref.number);
    }
    if (recent.size>=8) recent.delete(recent.keys().next().value);
    recent.set(ref,out);
    return out;
  }
  function rank(ref,mask) {
    const m=canonical(ref,mask);
    if (m===null) return -1;
    const r=popcount(m), base=start(ref,r)-ref.first, list=masks(ref);
    let lo=base, hi=base+ref.by_openings[r];
    while (lo<hi) {
      const mid=(lo+hi)>>>1;
      if (list[mid]<m) lo=mid+1;
      else hi=mid;
    }
    return list[lo]===m?lo-base:-1;
  }
  function unrank(ref,r,i) {
    if (!Number.isInteger(r) || !Number.isInteger(i) || i<0 || i>=(ref.by_openings[r]||0)) return null;
    return masks(ref)[start(ref,r)-ref.first+i];
  }
  function lookup(n) {
    if (!Number.isInteger(n) || n<1 || n>total) return null;
    let lo=0,hi=cores.length;
    while (lo+1<hi) {
      const mid=(lo+hi)>>>1;
      if (cores[mid].first<=n) lo=mid;
      else hi=mid;
    }
    const ref=cores[lo];
    let i=n-ref.first,r=0;
    while (i>=ref.by_openings[r]) i-=ref.by_openings[r++];
    return {ref,r,i,mask:unrank(ref,r,i)};
  }
  function number(cut,bevels,mask) {
    const frame=placement(cut,bevels);
    if (!frame || !valid(frame.core,mask)) return null;
    const i=rank(frame.ref,move(frame.to,mask));
    return i<0?null:start(frame.ref,popcount(mask))+i;
  }
  return {cores,total,lookup,placement,number,start,move,members,bit,maskOf,valid,rank,unrank,canonical};
})();
