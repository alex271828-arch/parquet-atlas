// Run node research/parquet_beveled_icosahedron_explorer_check.js [site asset directory].
// Use the exact feasibility tests from parquet_beveled_icosahedral_cuts.py
// as input. Recover the group directly from adjacency, enumerate matchings,
// then count opening orbits by minimum representatives instead of Burnside.
'use strict';
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const output = path.resolve(__dirname,'../output');
const dist = process.argv[2] || path.join(output,'dodecahedral-explorer/dist');
const src = ['ico-data','bi-data','bi-index'].map(f=>fs.readFileSync(path.join(dist,f+'.js'),'utf8'));
const [I,B] = new Function(src.join('\n')+'\nreturn [IcoData,BiIndex]')();
const data = JSON.parse(fs.readFileSync(path.join(output,'parquet-beveled-icosahedral-cuts.json'),'utf8'));
const {labels,edges,cores} = data;
const start = performance.now();
for (const key of ['labels','edges','faces','group']) assert.deepEqual(I[key],data[key]);
assert.equal(B.total,1094453);
assert.equal(cores.length,1003);
assert.equal(B.cores.length,cores.length);
for (const n of [0,-1,0.5,NaN,Infinity,B.total+1]) assert.equal(B.lookup(n),null);

const vertices = [...labels];
const ordered = s=>[...s].sort().join('');
const adjacent = (a,b)=>edges.includes(ordered(a+b));
const group = [];
function extend(prefix) {
  if (prefix.length===labels.length) group.push(prefix);
  else for (const x of vertices) {
    if (prefix.includes(x)) continue;
    if ([...prefix].every((y,i)=>adjacent(y,x)===adjacent(labels[i],labels[prefix.length]))) extend(prefix+x);
  }
}
extend('');
assert.equal(group.length,120);
assert.deepEqual(group,data.group);
const bit = e=>1<<edges.indexOf(e);
const mask = a=>a.reduce((m,e)=>m|bit(e),0);
const cutMask = a=>[...a].reduce((m,x)=>m|(1<<labels.indexOf(x)),0);
const image = (g,word)=>ordered([...word].map(x=>g[labels.indexOf(x)]));
const transport = (g,list)=>list.map(e=>image(g,e)).sort();
const edgeAction = new Map();
for (const g of group) {
  const action = edges.map(e=>bit(image(g,e)));
  assert.equal(new Set(action).size,30);
  edgeAction.set(g,action);
  for (const [i,b] of action.entries()) assert.equal(B.move(g,1<<i),b);
}
for (const e of edges) assert.equal(B.bit(e),bit(e));
function move(action,m) {
  let out=0;
  while(m) {
    out |= action[31-Math.clz32(m&-m)];
    m &= m-1;
  }
  return out;
}
const key = (cut,matching)=>cut+'/'+matching;
const references = new Map(cores.map((c,i)=>[key(c.cut,mask(c.bevels)),i]));
assert.equal(references.size,cores.length);
assert.equal(new Set(cores.map(c=>c.core)).size,cores.length);

// Generate all nonempty matchings at each orbit representative of cuts.
// This includes combinations rejected by the exact geometric tests.
const stabilizers = new Map();
let matchingOrbits=0;
for (let s=0;s<4096;s++) {
  const cut = vertices.filter((_,i)=>s&(1<<i)).join('');
  if (group.some(g=>cutMask(image(g,cut))<s)) continue;
  const H = group.filter(g=>image(g,cut)===cut);
  const eligible = edges.filter(([a,b])=>!cut.includes(a) && !cut.includes(b));
  assert.equal(B.placement(cut,[]),null);
  function extendMatching(matching,used,j) {
    for (let i=j;i<eligible.length;i++) {
      const e=eligible[i];
      if (used.includes(e[0]) || used.includes(e[1])) continue;
      const next=matching.concat(e), m=mask(next);
      extendMatching(next,used+e,i+1);
      if (H.some(g=>move(edgeAction.get(g),m)<m)) continue;
      matchingOrbits++;
      const k=key(cut,m), id=references.get(k);
      const p=B.placement(cut,next);
      if (id===undefined) {
        assert.equal(p,null,k);
        continue;
      }
      assert(p && p.ref===B.cores[id],k);
      const G=H.filter(g=>move(edgeAction.get(g),m)===m);
      assert.equal(G.length,cores[id].stabilizer);
      stabilizers.set(k,G.map(g=>edgeAction.get(g)));
    }
  }
  extendMatching([],'',0);
}
assert.equal(matchingOrbits,2356);
assert.equal(stabilizers.size,cores.length);

function matrix(rows) {
  const bins=Array.from({length:11},()=>Array(6).fill(0));
  for (const c of rows) bins[c.cut.length][c.bevels.length-1]+=c.types;
  return bins;
}
const expected=matrix(cores);
assert.deepEqual(matrix(B.cores),expected);
let combinations=0, admissible=0, types=0, bins=0, transported=0;
const sectors={B:0,Z:0,C6:0};
const counted=matrix([]);
const popcount=m=>{
  let n=0;
  for (;m;m&=m-1) n++;
  return n;
};
for (const [id,c] of cores.entries()) {
  const ref=B.cores[id];
  for (const field of Object.keys(c)) assert.deepEqual(ref[field],c[field],c.core+' '+field);
  assert.equal(ref.number,id+1);
  assert.equal(ref.first,types+1);
  assert.equal(ref.types,c.pass_B+c.later);
  assert.equal(c.in_pass_B_branch,c.pass_B>0);
  if (!c.in_pass_B_branch) {
    assert.equal(c.types,1);
    assert.equal(c.contacts.length,0);
  }
  sectors[c.sector??'B']+=c.types;
  const {cut,bevels}=c, k=key(cut,mask(bevels));
  const H=stabilizers.get(k);
  const contacts=edges.filter(([a,b])=>cut.includes(a) && cut.includes(b));
  assert.deepEqual(c.contacts,contacts);
  const all=mask(contacts), P=mask(c.P), N=mask(c.N);
  assert.equal(B.maskOf(contacts),all);
  assert.deepEqual(B.members(all),contacts);
  assert.equal((P|N)&~all,0);
  assert.equal(P&N,0);
  assert.equal(c.rule,N?'balance':P?'required':'free');
  const accepts=m=>c.rule==='free' || (c.rule==='required' ? !!(m&P) : !!(m&P)===!!(m&N));
  assert.equal(B.valid(ref,mask(bevels)),false);
  assert.equal(B.number(cut,bevels,mask(bevels)),null);

  // Enumerate subsets on a dense list of contact indices and expand
  // each into a host mask. For equal weights the first mask in each
  // orbit must have the next rank in that weight's bin.
  const histogram=Array(contacts.length+1).fill(0);
  let first=types+1;
  const starts=c.by_openings.map((count,r)=>{
    const n=first;
    assert.equal(B.start(ref,r),n);
    assert.equal(B.unrank(ref,r,-1),null);
    assert.equal(B.unrank(ref,r,count),null);
    first+=count;
    return n;
  });
  const samples=new Map(), sites=contacts.map(bit);
  for (let subset=0;subset<2**sites.length;subset++) {
    let m=0;
    for (let j=0;j<sites.length;j++) if (subset&(1<<j)) m|=sites[j];
    combinations++;
    const ok=accepts(m);
    assert.equal(B.valid(ref,m),ok);
    let least=m;
    for (const a of H) {
      const q=move(a,m);
      assert.equal(accepts(q),ok);
      least=Math.min(least,q);
    }
    if (!ok) {
      assert.equal(B.canonical(ref,m),null);
      assert.equal(B.rank(ref,m),-1);
      assert.equal(B.number(cut,bevels,m),null);
      samples.set(m,null);
    } else {
      admissible++;
      assert.equal(B.canonical(ref,m),least);
      const r=popcount(m), i=B.rank(ref,m);
      assert.equal(B.unrank(ref,r,i),least);
      if (m===least) {
        assert.equal(i,histogram[r]++);
        const n=starts[r]+i;
        const t=B.lookup(n);
        assert(t && t.ref===ref && t.r===r && t.i===i && t.mask===m,k+' #'+n);
        assert.equal(B.number(cut,bevels,m),n);
        if (i===0 || i===c.by_openings[r]-1) samples.set(m,n);
        types++;
      }
    }
  }
  assert.deepEqual(histogram,c.by_openings,k);
  assert.equal(types+1,first);
  const count=histogram.reduce((s,x)=>s+x,0);
  assert.equal(count,c.types);
  counted[cut.length][bevels.length-1]+=count;
  bins+=histogram.filter(Boolean).length;

  // Three deterministic changes of labels per core and all 120 changes
  // for every exceptional entry. Placement may choose any valid carrier.
  const permutations=c.in_pass_B_branch?[1,53,109].map(j=>group[(id+j)%120]):group;
  for (const g of permutations) {
    const S=image(g,cut), M=transport(g,bevels);
    const p=B.placement(S,M);
    assert(p && p.ref===ref);
    const {core,to,from}=p;
    assert(group.includes(to) && group.includes(from));
    assert(vertices.every((v,i)=>to[labels.indexOf(from[i])]===v));
    assert.equal(core.cut,S);
    assert.equal(image(to,S),cut);
    assert.deepEqual(core.bevels,M);
    assert.deepEqual(transport(to,M),bevels);
    for (const name of ['contacts','P','N']) assert.deepEqual(core[name],transport(from,c[name]));
    for (const [m,n] of samples) {
      const q=move(edgeAction.get(g),m);
      assert.equal(B.valid(core,q),n!==null);
      assert.equal(B.number(S,M,q),n);
      transported++;
    }
  }
}
assert.deepEqual(sectors,{B:1094436,Z:9,C6:8});
assert.deepEqual(counted,expected);
assert.equal(types,B.total);
console.log({matchingOrbits,cores:cores.length,combinations,admissible,bins,types,sectors,
             transported,matrix:counted,seconds:(performance.now()-start)/1000});
