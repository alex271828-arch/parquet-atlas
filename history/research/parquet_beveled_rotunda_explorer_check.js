// Run node research/parquet_beveled_rotunda_explorer_check.js [directory containing the site assets].
// Compare all labels, matching orbits and opening masks with the browser index.
// The opening inequalities come from the exact intrinsic closure calculation
// in parquet_beveled_rotunda_explorer_index.py. Here we enumerate subsets
// directly, independently of the Burnside calculation of their counts.
'use strict';
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const output = path.resolve(__dirname,'../output');
const dist = process.argv[2] || path.join(output,'dodecahedral-explorer/dist');
const src = ['rot-data','rot-index','br-data','br-index'].map(f => fs.readFileSync(path.join(dist,f+'.js'),'utf8'));
const [R,B] = new Function(src.join('\n')+'\nreturn [RotIndex,BrIndex]')();
const start = performance.now();

// All fields through the parent identifier are comma-free. The final graph
// field contains quoted commas and is never split into the columns we use.
const lines = fs.readFileSync(path.join(output,'parquet-remaining-cores.csv'),'utf8').trim().split(/\r?\n/);
const columns = lines.shift().split(',');
const census = new Map();
for (const line of lines) {
  const row = line.split(',',11);
  const field = key => row[columns.indexOf(key)];
  if (field('construction') !== 'paired_rotundas') continue;
  const uid = field('core'), total = Number(field('types'));
  assert.match(uid,/^[a-f0-9]{64}$/);
  assert(!census.has(uid));
  assert.equal(total,Number(field('pass_B'))+Number(field('later')));
  census.set(uid,{total,parent:field('parent'),contacts:Number(field('contacts')),b:Number(field('matching_size'))});
}
assert.equal(census.size,1292);
assert.equal(B.cores.length,census.size);
assert.equal(B.total,1361433);
for (const i of [0,1.5,-1,B.total+1,NaN,Infinity]) assert.equal(B.type(i),null);

// Construct each cap as a five-cycle and its hub. The full seam group acts
// simultaneously on the two cycles, possibly exchanging them.
const edges = [];
for (let base=20; base<=25; base+=5) {
  for (let i=0;i<5;i++) edges.push([base+i,30+(base-20)/5]);
  for (let i=0;i<5;i++) edges.push([base+i,base+(i+1)%5]);
}
const sites = edges.map((_,i)=>i);
const full = [];
for (const flip of [false,true]) for (const step of [1,-1]) for (let offset=0;offset<5;offset++) {
  const g = [];
  for (let v=20;v<30;v++) {
    const side = Number((v>=25)!==flip);
    g[v]=20+5*side+(offset+step*(v%5)+5)%5;
  }
  g[30] = flip?31:30;
  g[31] = flip?30:31;
  for(const [i,[a,b]] of edges.entries()) {
    g[i] = edges.findIndex(e=>e.includes(g[a]) && e.includes(g[b]));
  }
  assert.equal(new Set(g).size,32);
  full.push(g);
}
const fixed = (s,g)=>s.every(i=>s.includes(g[i]));
const bits = S=>S.reduce((acc,i)=>acc+(1<<i),0);
const labels = S=>S.slice().sort((a,b)=>a-b).join(',');
const image = (m,g)=> {
  let n=0;
  for(let i=0;m;i++,m>>>=1) if(m&1) n|=1<<g[i];
  return n;
};
const rep = (m,G)=>G.reduce((r,g)=>Math.min(r,image(m,g)),Infinity);
const sub = (S,n)=>S.filter((_,i)=>n&(1<<i));
const parentByChoice = new Map();
const labelledSeams = new Set();
const matchingOrbits = new Set();
let restorations=0, matchings=0, transported=0;
for (const j of R.joins) {
  if (j.kind!=='seam') {
    for (const c of j.cores) assert(c.R.every(v=>v>=30));
    continue;
  }
  for (const g of full) labelledSeams.add(labels(j.shifts.map(v=>g[v])));
  const available = [...j.shifts,30,31];
  const seamGroup = full.filter(g=>fixed(j.shifts,g));
  for (let r=0;r<2**available.length;r++) {
    const tips = sub(available,r);
    const parents = j.cores.filter(c=>c.R.length===tips.length && seamGroup.some(g=>tips.every(i=>c.R.includes(g[i]))));
    assert.equal(parents.length,1);
    const parent = parents[0];
    const carrying = seamGroup.filter(g=>tips.every(i=>parent.R.includes(g[i])));
    const allowed = sites.filter(s=>edges[s].every(i=>tips.includes(i)));
    restorations++;
    assert.equal(B.locate(j.id,tips,0,0),null);
    for (let b=1;b<2**allowed.length;b++) {
      const choice = sub(allowed,b);
      const match = bits(choice);
      if (new Set(choice.flatMap(s=>edges[s])).size!==2*choice.length) {
        assert.equal(B.locate(j.id,tips,match,0),null);
        continue;
      }
      matchings++;
      const key = parent.id+'/'+rep(match,carrying);
      const located = B.locate(j.id,tips,match,0);
      assert(located && located.core.parent===parent.id && located.core.matchMask===rep(match,carrying));
      const {core:c,permutation:g} = located;
      assert(carrying.some(h=>h.every((x,i)=>x===g[i])));
      assert.equal(image(match,g),c.matchMask);
      assert(!parentByChoice.has(key) || parentByChoice.get(key)===c);
      parentByChoice.set(key,c);
      matchingOrbits.add(c.uid);
      const contacts = sites.filter(s=>edges[s].every(i=>!tips.includes(i)));
      for (const mask of [bits(contacts),bits(contacts.filter((_,i)=>i%2)),bits(contacts.slice(0,1))]) {
        const q = B.locate(j.id,tips,match,mask);
        assert(q.core===c && image(mask,q.permutation)===q.mask);
        assert.equal(image(match,q.permutation),c.matchMask);
        assert.equal(R.rank(c,q.mask),R.rank(c,image(mask,g)));
        transported++;
      }
    }
  }
}
assert.equal(labelledSeams.size,243);
assert.equal(parentByChoice.size,census.size);
assert.deepEqual(matchingOrbits,new Set(census.keys()));

const parents = new Map(), ids = new Set();
let combinations=0, admissible=0, types=0, bins=0;
const size = new Uint8Array(1<<20);
for(let m=1;m<size.length;m++) size[m]=size[m>>1]+(m&1);
const matrix = Array(9).fill(0), coreMatrix = Array(9).fill(0);
for (const c of B.cores) {
  assert(!ids.has(c.id)); ids.add(c.id);
  assert.equal(c.start,1+types);
  const reference = census.get(c.uid);
  assert(reference && c.total===reference.total && c.b===reference.b);
  assert(!parents.has(c.parent) || parents.get(c.parent)===reference.parent);
  parents.set(c.parent,reference.parent);
  assert.equal(c.matchMask,bits(c.bevels));
  assert.equal(c.b,c.bevels.length);
  assert.equal(c.p,c.R.filter(i=>i>=30).length);
  assert.equal(c.cell,3*(c.b-1)+c.p);
  assert(parentByChoice.get(c.parent+'/'+c.matchMask)===c);
  const H = full.filter(g=>fixed(c.R,g) && fixed(c.S,g) && fixed(c.bevels,g));
  assert.equal(c.symmetry,H.length);
  assert.deepEqual(c.group.map(g=>g.join(',')).sort(),H.map(g=>g.join(',')).sort());
  const contacts = sites.filter(s=>edges[s].every(i=>!c.R.includes(i)));
  assert.equal(reference.contacts,contacts.length);
  assert.deepEqual(c.sites,contacts);
  assert.equal(c.available,bits(contacts));
  assert.equal(c.matchMask&c.available,0);
  assert.equal(R.rank(c,c.matchMask),-1);
  const rules = c.pairs;
  for (const lr of rules) for (const side of lr) assert(side===-1 || (side&c.available)===side);

  // Enumerate direct subsets in numerical order, then bucket by cardinality.
  // The index uses this order for the least mask of each orbit.
  const binsBySize = Array.from({length:21},()=>[]);
  const valid = m=>rules.every(([a,b])=>(a===-1 || !!(m&a))===(b===-1 || !!(m&b)));
  for(let n=0;n<2**contacts.length;n++) {
    const m=bits(sub(contacts,n));
    combinations++;
    if (!valid(m)) {
      assert.equal(R.rank(c,m),-1);
      assert.equal(R.canonical(c,m),null);
      continue;
    }
    admissible++;
    const least=rep(m,H);
    assert.equal(R.canonical(c,m),least);
    assert(H.every(g=>valid(image(m,g))));
    if (m===least) binsBySize[size[m]].push(m);
  }
  const histogram=binsBySize.map(row=>row.length);
  assert.deepEqual(c.counts,histogram);
  bins+=histogram.filter(Boolean).length;
  const observed = R.masks(c);
  assert.equal(observed.length,c.total);
  let rank=0;
  for(const row of binsBySize) for(const m of row) {
    assert.equal(observed[rank],m);
    const actual=B.type(++types);
    assert(actual.core===c && actual.mask===m);
    for (const g of H) assert.equal(R.rank(c,image(m,g)),rank);
    rank++;
  }
  assert.equal(rank,reference.total);
  matrix[c.cell]+=rank;
  coreMatrix[c.cell]++;
}
assert.equal(parents.size,511);
assert.equal(new Set(parents.values()).size,511);
assert.equal(types,B.total);
assert.deepEqual(matrix,[583249,708780,26276,5526,31782,5341,0,310,169]);
assert.deepEqual(coreMatrix,[75,475,400,8,95,218,0,3,18]);
assert.equal(B.cells.length,9);
for (const [i,cell] of B.cells.entries()) {
  assert.equal(cell.id,i);
  assert.equal(cell.b,1+Math.floor(i/3));
  assert.equal(cell.p,i%3);
  assert.equal(cell.total,matrix[i]);
  assert.equal(cell.base,matrix.slice(0,i).reduce((s,t)=>s+t,0));
  assert.equal(cell.list.length,coreMatrix[i]);
  assert(cell.list.every(c=>c.cell===i));
}
console.log({restorations,matchings,transported,parents:parents.size,cores:ids.size,bins,
             combinations,admissible,types,matrix,seconds:(performance.now()-start)/1000});
