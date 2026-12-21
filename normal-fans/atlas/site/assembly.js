// Fan placements, support unions and rank in the finite catalogue.
(() => {
  'use strict';
  function bytes(s) {
    if (Uint8Array.fromBase64) return Uint8Array.fromBase64(s);
    const raw=atob(s), out=new Uint8Array(raw.length);
    for (let i=0;i<raw.length;i++) out[i]=raw.charCodeAt(i);
    return out;
  }
  async function inflate(data) {
    const stream = new Blob([data]).stream().pipeThrough(new DecompressionStream('deflate'));
    return new Uint8Array(await new Response(stream).arrayBuffer());
  }
  const json = async s => JSON.parse(new TextDecoder().decode(await inflate(bytes(s))));
  const bits = n => {
    const out = [];
    for (;n;n &= n-1) out.push(31-Math.clz32(n&-n));
    return out;
  };
  const union = gs => Array.from(gs).reduce((a,b) => a|b,0);
  const fits = (x,t) => (x&t)===x;
  const generators = (b,p) => b.gen.filter(g => fits(g,p.cap));
  function represent(b,mask) {
    if (!mask) return b.gen.includes(0)? [] : null;
    const gs = b.gen.filter(g=>g && fits(g,mask));
    if (union(gs)!==mask) return null;
    let left=mask, selected=[];
    while (left) {
      let winner=0, top=0;
      for (const g of gs) {
        const n=bits(g&left).length;
        if (n>top) { winner=g;top=n; }
      }
      selected.push(winner);left &= ~winner;
    }
    for (const g of [...selected]) {
      const rest=selected.filter(t=>t!==g);
      if (union(rest)===mask) selected=rest;
    }
    return selected;
  }
  function allUnions(gs,limit=512) {
    const out=new Set();
    for (const g of gs) {
      out.add(g);
      for(const m of out) {
        out.add(g|m);
        if (out.size>limit) return null;
      }
    }
    return [...out].sort((a,b)=>a-b);
  }
  const canon = (b,m) => {
    const sites = bits(m);
    let v=m;
    for(const perm of b.group) {
      let k=0;
      for(const i of sites) k|=1<<perm[i];
      if (k<v) v=k;
    }
    return v;
  };
  function first(n, pred) {
    let l=0,r=n;
    while(l<r) {
      const mid=(l+r)>>>1;
      if(pred(mid)) r=mid;else l=mid+1;
    }
    return l;
  }
  const cache=new Map();
  let db,index,reverse;
  async function masks(b,i) {
    if (b.types===1) return [0];
    const [start,size,last]=b.chunks[i];
    if (cache.has(start)) return cache.get(start);
    // Decode only the base64 quartets intersecting this one compressed page.
    const slice=index.slice(Math.floor(start/3)*4,Math.ceil((start+size)/3)*4);
    const data=await inflate(bytes(slice).subarray(start%3,start%3+size));
    const result=new Uint32Array(Math.min(db.step,b.types-i*db.step));
    let v=0,k=0,shift=0;
    for(const c of data) {
      v+=(c&127)<<shift;
      if(c<128) {result[k++]=v;shift=0;} else shift+=7;
    }
    if(k!==result.length || v!==last) throw new Error('Inconsistent address index');
    if(cache.size>=24) cache.delete(cache.keys().next().value);
    cache.set(start,result);
    return result;
  }
  // A PP keeps its original global number. Fix the low (new) sites first.
  // The remaining sites are a permutation of those in its address interval.
  function address(b,m) {
    if (!b.new) return {block:db.legacy[b.legacy[0]], mask:m};
    const row=b.slices[m & ((1<<b.new)-1)];
    if (!row) throw new Error('This choice has no finite PP address.');
    const [j,perm]=row;
    let mask=0;
    for(let i=0;i<perm.length;i++) if(m & (1<<perm[i])) mask |= 1<<i;
    return {block:db.legacy[j], mask};
  }
  function fromAddress(j,m) {
    const {block,setting,perm}=reverse[j];
    if (!perm) return {block,mask:m};
    let mask=setting;
    for (let i=0;i<perm.length;i++) if(m & (1<<i)) mask |= 1<<perm[i];
    return {block,mask};
  }
  function identify(b,m) {
    const {block,mask}=address(b,m);
    return rankAddress(block,mask);
  }
  async function rankAddress(b,m) {
    if (b.types===1) return b.start;
    const v=canon(b,m);
    const k=first(b.chunks.length,i=>b.chunks[i][2]>=v);
    const page=await masks(b,k);
    const t=first(page.length,i=>page[i]>=v);
    if(page[t]!==v) throw new Error('Selection outside the finite index');
    return b.start+k*db.step+t;
  }
  async function locate(id,prefer) {
    if (!Number.isInteger(id)||id<1||id>db.total) throw new Error('Enter a number from 1 to '+db.total.toLocaleString('en-US')+'.');
    const a=db.legacy[first(db.legacy.length,i=>i>0 && db.legacy[i].start>id)-1];
    const offset=id-a.start, old=(await masks(a,Math.floor(offset/db.step)))[offset%db.step];
    const {block:b,mask:m}=fromAddress(a.id,old);
    for (const host of [prefer,...b.hosts]) {
      const route=host?.routes.find(r=>r.id===b.id);
      if(!route) continue;
      const i=route.pos.findIndex(p=>fits(m,p.cap));
      if(i>=0) return {host,route,i,chosen:represent(b,m)};
    }
    throw new Error('No placement found');
  }
  async function load() {
    if(!window.DecompressionStream) throw new Error('Please use a current version of Safari, Firefox, Edge or Chrome.');
    const [a,hosts]=await Promise.all([json(window.PPCatalogue),json(window.PPHosts)]);
    index=window.PPAddresses;
    window.PPAddresses=window.PPHosts=window.PPCatalogue=null;
    db={...a,hosts,total:0};
    reverse=new Array(a.legacy.length);
    for(const b of a.blocks.slice(1)) {
      b.hosts=[];db.total+=b.types;
      if (!b.new) reverse[b.legacy[0]]={block:b};
      else for (const [v,[j,perm]] of Object.entries(b.slices)) {
        // Equivalent settings can differ by a symmetry of the core. The
        // placement caps on each maximal fan are closed under these symmetries.
        if(!reverse[j]) reverse[j]={block:b,setting:Number(v),perm};
      }
    }
    for(const h of Object.values(hosts)) {
      h.routes=a.routes[h.source];
      h.top=a.tops[h.source];
      h.expandable=h.routes.filter(r=>r.pos.some(p=>p.cap)).length;
      h.total=h.routes.reduce((n,r)=>n+r.n,0);
      for(const r of h.routes) {
        r.block=a.blocks[r.id];
        r.block.hosts.push(h);
        r.nGen=Math.max(...r.pos.map(p=>generators(r.block,p).length));
      }
    }
    return db;
  }
  window.Assembly={load,locate,identify,canon,represent,generators,allUnions,union,bits,fits,masks,address,fromAddress,rankAddress};
})();
