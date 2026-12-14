// node research/parquet_filter_dodeca.js
// One uint32 LE for each decorated dodecahedron in actual Atlas order.
// Bit i records presence of cyclic angle word i of tmp/final-pass.json.
'use strict';
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path');
const root=path.resolve(__dirname,'..'),tmp=path.join(root,'tmp');
const read=f=>fs.readFileSync(path.join(root,'output','dodecahedral-explorer','dist',f+'.js'),'utf8');
const load=f=>JSON.parse(fs.readFileSync(path.join(tmp,f+'.json'),'utf8'));
const ledger=load('final-pass'),audit=load('final-dodeca-bridge');
new Function(['host','atlas-data','atlas','geometry'].map(read).join('\n;\n'))();
const setup=read('explorer').split('for (let m=0;m<4;m++)')[0];
const {rank,totals}=new Function('AtlasUI','return '+setup+'return {rank,totals};})();')({sum:a=>a.reduce((s,x)=>s+x,0)});
const names=ledger.passes;
const {C3,C4,C5,C6,C10,A,Z,B}=Object.fromEntries(names.map((name,i)=>[name,1<<i]));
const words=new Map();
for (const [i,a] of ledger.angle_words.entries()) {
  for (const w of [a,a.slice().reverse()]) for (let j=0;j<w.length;j++){
    const key=w.slice(j).concat(w.slice(0,j)).join(',');
    if(words.has(key))assert.equal(words.get(key),1<<i);
    words.set(key,1<<i);
  }
}
const corners=[];
for(let i=0;i<12;i++)for(let j=i+1;j<12;j++)for(let k=j+1;k<12;k++){
  const p=[i,j,k],e=[];
  host.edges.forEach(([a,b],n)=>{if(p.includes(a)&&p.includes(b))e.push(1<<n)});
  if(e.length===3)corners.push([p,e.reduce((s,x)=>s|x)]);
}
assert.equal(corners.length,20);
function angle(p,a,b){
  let dot=0,uu=0,vv=0;
  for(let j=0;j<3;j++){const u=a[j]-p[j],v=b[j]-p[j];dot+=u*v;uu+=u*u;vv+=v*v;}
  const k=2*Math.PI/(Math.PI-Math.acos(dot/Math.sqrt(uu*vv)));
  assert(Math.abs(k-Math.round(k))<1e-7);
  return Math.round(k);
}
function viewerMask(recipe){
  const {vertices:V,faces:F}=buildSolid(recipe);
  let mask=0;
  for (const {v} of F) {
    const w=v.map((a,j)=>angle(V[a],V[v[(j+v.length-1)%v.length]],V[v[(j+1)%v.length]])).join(',');
    const bit=words.get(w);
    if(!bit)throw Error('Unknown maximal face '+w);
    mask|=bit;
  }
  return mask;
}
// A corner is an equilateral triangle modified by three possible bevels.
// Each collapsed panel shrinks one side between bevels to a point.
// With no collapse, 0/1/2/3 bevels give C3, Z, B, C6 respectively.
// One collapse forces two incident bevels. The two surviving 60-degree
// angles are opposite (A), unless the third bevel replaces one with two
// 120-degree angles (B). Two collapses leave adjacent 60s (Z), three
// leave a triangle. A changed center removes the entire incident disk.
function cornerRule(g){
  const plain=[],one=[];
  let always=0;
  if(g.D.length>g.M.length)always|=C5;
  if(12>g.D.length+g.U.length)always|=C10;
  if(g.U.length>g.T.length||g.phases.includes(1))always|=C3|C4|C5;
  if(g.T.length||g.phases.includes(2))always|=Z|C4|C10;
  if(g.phases.includes(0))always|=C10;
  assert.equal(g.forced.filter(e=>host.edges[e].some(i=>g.M.includes(i))).length,5*g.M.length);
  for(const [p,m] of corners){
    const n=p.filter(i=>g.D.includes(i)).length;
    if(p.some(i=>g.M.includes(i))){assert.equal(n,3);continue;}
    if(n===3)always|=C3;
    if(n===2)always|=Z;
    if(n===1)one.push(m);
    if(n===0)plain.push(m);
  }
  return S=>{
    let bm=0;
    for(let j=0;j<S.length;j++)bm|=1<<S[j];
    let ans=always;
    if(S.length>5*g.M.length)ans|=C4;
    for(let j=0;j<plain.length;j++){
      const q=plain[j],e=q&bm;
      ans|=e===0?C3:e===q?C6:(e&(e-1))?B:Z;
    }
    for(let j=0;j<one.length;j++){
      const q=one[j];ans|=(q&bm)===q?B:A;
    }
    return ans;
  };
}
function describe(mask){return names.filter((_,i)=>mask&1<<i).join(',');}
const buffers=Buffer.alloc(ledger.row_totals[0]*4);
let ordinal=0,checked=0,groups=0,blocks=0;
const histogram={},cells={},passTotals=names.map(()=>0);
const seen=new Set();
function put(mask,cell){
  buffers.writeUInt32LE(mask,4*ordinal++);
  histogram[mask]=(histogram[mask]||0)+1;
  const first=31-Math.clz32(mask&-mask);
  passTotals[first]++;
  const p=names[first];cell[p]=(cell[p]||0)+1;
}
for(let m=0;m<4;m++)for(let u=0;u<4;u++){
  const key=m+','+u;
  if(!totals[key])continue;
  const start=ordinal+1,cell={};
  for(const g of atlas[key]){
    groups++;
    const presence=cornerRule(g);
    assert.equal(g.start,ordinal+2-start);
    for(const [k,n] of g.counts.entries()){
      if(n)blocks++;
      for(let q=0;q<n;q++){
        const S=bevels(g,k,q);
        const mask=presence(S);
        if(!(mask&B)||q===0||q===n-1||q===n>>>1||ordinal%2017===0||!seen.has(mask)){
          assert.equal(rank(g,k,locate(g,S)),ordinal+2-start);
          const direct=viewerMask({...g,S});
          assert.equal(mask,direct,JSON.stringify({key,local:ordinal+2-start,computed:describe(mask),viewer:describe(direct)}));
          checked++;seen.add(mask);
        }
        put(mask,cell);
      }
    }
  }
  assert.equal(ordinal-start+1,totals[key]);
  for(const p of names)assert.equal(cell[p]||0,audit.counts[key][p]||0);
  cells[key]={first:start,last:ordinal,count:totals[key],passes:cell};
  console.log(key,ordinal,'checked',checked);
}
assert.equal(viewerMask({D:[],bare:true}),C5);
checked++;
const bare={};put(C5,bare);
cells.bare={first:ordinal,last:ordinal,count:1,passes:bare};
assert.equal(ordinal,ledger.row_totals[0]);
assert.equal(groups,218);assert.equal(blocks,1705);
assert.deepEqual(passTotals,ledger.rows[0]);
const faces={};
const inventories=Object.entries(histogram).map(([m,n])=>{
  for (const [i,name] of names.entries())if(m&1<<i)faces[name]=(faces[name]||0)+n;
  return {mask:+m,faces:describe(+m),types:n};
});
const digest=require('node:crypto').createHash('sha256').update(buffers).digest('hex');
const summary={ordinal,checked,groups,blocks,passTotals,cells,faces,distinct:inventories.length,sha256:digest};
fs.writeFileSync(path.join(tmp,'filter-1.bin'),buffers);
fs.writeFileSync(path.join(tmp,'filter-1.json'),JSON.stringify({...summary,inventories},null,2)+'\n');
console.log(summary);
