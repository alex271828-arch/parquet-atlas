// Recreate the public Atlas addresses, using its own model readers and rank order.
// Use the pinned PP Atlas submodule or pass the path to its site directory.
'use strict';
const path = require('node:path');
const fs = require('node:fs');
const zlib = require('node:zlib');
const assert = require('node:assert/strict');
const site = process.argv[2] || path.resolve(__dirname, '../../../atlas/site');
const source = path.join(__dirname, 'inputs/pp-assembly');
if (!fs.existsSync(path.join(site, 'face-index.js'))) {
  throw new Error('Initialize the PP Atlas submodule or run node build/links.cjs /path/to/pp-atlas/site');
}
const destination = path.join(__dirname, '../site/data/links.js');
const file = name => fs.readFileSync(path.join(site, name), 'utf8');
const read = (files, names) => Function(files.split(' ').map(f=>file(f+'.js')).join('\n;\n')+'\nreturn '+names)();
const index = read('face-index', 'FaceIndex');
const {blocks, supplement} = JSON.parse(zlib.gunzipSync(fs.readFileSync(path.join(source,'catalogue.json.gz')))
  .toString().replace(/\b\d{16,}\b/g, '"$&"'));
const pack = fs.readFileSync(path.join(source, 'index.pack'));
const fans = {...JSON.parse(fs.readFileSync(path.join(source, 'fans.json'))),...supplement};
const full = r => (1<<r.bits.length)-1;
const compact = data => JSON.stringify(data);
function bits(mask) {
  const out=[];
  for (;mask;mask&=mask-1) out.push(31-Math.clz32(mask&-mask));
  return out;
}

// Keep a witness dart for each position of the canonical map. In the reversed
// orientation an outgoing edge is the previous dart of the original face.
function canonical(k,n,o,mark) {
  const N=k.length, p=new Uint16Array(N), r=new Uint16Array(N);
  assert(N<512);
  let least=Infinity;
  for(let d=0;d<N;d++){p[n[d]]=d;least=Math.min(least,k[d]);}
  for(let d=0;d<N;d++)r[d]=n[o[p[d]]];
  let best=null, witnesses;
  const id=new Int16Array(N), q=new Uint16Array(N);
  let temp=new Uint32Array(N);
  for(const rev of [false,true]) {
    const next=rev?p:n, opp=rev?r:o;
    roots: for(let x=0;x<N;x++)if(k[x]===least){
      id.fill(-1);id[x]=0;q[0]=x;
      let count=1, tied=!!best;
      for(let j=0;j<count;j++){
        const d=q[j], a=next[d],b=opp[d];
        if(id[a]<0){id[a]=count;q[count++]=a;}
        if(id[b]<0){id[b]=count;q[count++]=b;}
        const code=(k[d]<<18)|(id[a]<<9)|id[b];
        if(tied&&code>best[j])continue roots;
        tied=tied&&code===best[j];
        temp[j]=code;
      }
      assert.equal(count,N);
      if(!tied){
        [best,temp]=[temp,best||new Uint32Array(N)];
        if(mark)witnesses=Array.from(q,d=>mark[rev?p[d]:d]);
      }
    }
  }
  return {code:Buffer.from(best.buffer).toString('latin1'),marks:witnesses};
}

function host(rows) {
  const edges=[], stars=[], seen=new Set(), angles=[];
  let total=0;
  for(const [d,[,,e]] of rows.entries()){
    if(d<e) edges[d]=edges[e]=1n<<BigInt(total++);
    if(seen.has(d))continue;
    const ring=[];
    let q=d, angle=0;
    do {
      angles[q]=angle;
      ring.push(q);seen.add(q);q=rows[q][1];angle+=720/rows[q][0];
    }while(q!==d);
    assert.equal(angle,720);stars.push(ring);
  }
  return function assemble(block, mask, tagged=false) {
    let selected=BigInt(block.constant);
    const packets=new Map();
    for(const i of bits(mask)){
      let v=BigInt(block.bits[i]); selected|=v;
      if(tagged)for(;v;v&=v-1n) packets.set(v&-v,i);
    }
    const k=[], n=[], o=[], mark=tagged?[]:null;
    const jump=[],id=[],darts=[];
    for(const ring of stars){
      const live=ring.filter(d=>selected&edges[d]);
      if(!live.length)continue;
      if(live.length===2){
        const [a,b]=live;assert.equal(Math.abs(angles[a]-angles[b]),360);
        jump[a]=b;jump[b]=a;continue;
      }
      const base=k.length;
      const tags=tagged?live.map(d=>packets.get(edges[d])):[];
      const bevel=tagged&&block.mode==='bevel'&&tags.filter(t=>t!=null).length===2;
      let previous=live.at(-1);
      for(const [i,d] of live.entries()){
        const gap=(angles[d]-angles[previous]+720)%720;
        assert(gap&&720%gap===0);
        id[d]=k.length;darts.push(d);
        k.push(720/gap);
        n.push(base+(i+1)%live.length);
        if(tagged)mark.push(bevel?tags.find(t=>t!=null):block.mode==='open'?tags[i]:undefined);
        previous=d;
      }
    }
    for(const d of darts){
      let e=rows[d][2];
      while(jump[e]!=null)e=rows[jump[e]][2];
      assert(id[e]!=null);o.push(id[e]);
    }
    return canonical(k,n,o,mark);
  };
}
const handlers = Object.fromEntries(Object.entries(fans).map(([h,a])=>[h,host(a)]));
const assemble=(b,m,tagged=false)=>handlers[b.host](b,m,tagged);

function angle(v,u,w) {
  let dot=0,s=0,t=0;
  for(let i=0;i<3;i++){
    const a=u[i]-v[i], b=w[i]-v[i];
    dot+=a*b;s+=a*a;t+=b*b;
  }
  const a=2*Math.PI/(Math.PI-Math.acos(dot/Math.sqrt(s*t)));
  assert(Math.abs(a-Math.round(a))<1e-7);
  return Math.round(a);
}
function fromMesh({faces,vertices,opened=[]}, free=null) {
  const edge=(a,b)=>Math.min(a,b)*1024+Math.max(a,b);
  const sites=new Map(opened.map(({v,site})=>[edge(...v),site]));
  // Some readers store their face boundaries without a shared orientation.
  const neighbours=faces.map(()=>[]), owner=new Map();
  for(const [i,{v}] of faces.entries()){
    for(let j=0;j<v.length;j++){
      const a=v[j], b=v[(j+1)%v.length], e=edge(a,b), old=owner.get(e);
      if(old){
        const [h,u]=old;
        neighbours[i].push([h,u===a]);neighbours[h].push([i,u===a]);owner.delete(e);
      }else owner.set(e,[i,a]);
    }
  }
  assert.equal(owner.size,0);
  const flip=[0],todo=[0];
  for(const i of todo)for(const [h,same] of neighbours[i]){
    if(flip[h]==null){flip[h]=flip[i]^same;todo.push(h);}
    assert.equal(flip[h],flip[i]^same);
  }
  assert.equal(todo.length,faces.length);
  const k=[],n=[],o=[],mark=[];
  for(const [i,f] of faces.entries()){
    const {v,angles}=f, size=v.length,base=k.length;
    const bevel=free?.get(f.edge);
    for(let j=0;j<size;j++){
      const u=flip[i]?size-1-j:j;
      const a=v[u],b=v[(u+(flip[i]?size-1:1))%size],c=v[(u+(flip[i]?1:size-1))%size];
      const e=edge(a,b),other=owner.get(e),d=k.length;
      if(other==null)owner.set(e,d);
      else {o[other]=d;o[d]=other;}
      k.push(angles?.[u]??angle(vertices[a],vertices[b],vertices[c]));
      n.push(base+(j+1)%size);
      mark.push(bevel??sites.get(e));
    }
  }
  return canonical(k,n,o,mark);
}

// Identify each large family by the full labelled map with all sites enabled.
// Since each site carries its own wall or rectangle, a single map isomorphism
// also identifies every subassembly and its induced permutation of the sites.
const maxima=new Map(), entries=Array(blocks.length+1).fill(null);
for(const [i,b] of blocks.entries()){
  const t=assemble(b,full(b),true);
  assert(!maxima.has(t.code));maxima.set(t.code,[i+1,t.marks]);
}
console.log('Assembly blocks',maxima.size);
function register(f,cell,start,count,mesh,siteList,core) {
  const free=f===1?new Map(siteList.map((e,i)=>[e,i])):null;
  const t=fromMesh(mesh,free);
  assert(maxima.has(t.code),'Unmatched '+[f,cell,start,count]);
  const [j,marks]=maxima.get(t.code);
  const b=blocks[j-1];
  assert(!entries[j]);assert.equal(count,b.types);
  assert.equal(siteList.length,b.bits.length);
  const order=new Array(siteList.length).fill(-1);
  for(const [i,m] of marks.entries()){
    const x=t.marks[i];
    if(m==null){assert(x==null);continue;}
    assert(x!=null);
    const y=free?x:siteList.indexOf(x);
    assert(y>=0);
    if(order[m]!==-1)assert.equal(order[m],y);
    order[m]=y;
  }
  assert(!order.includes(-1));assert.equal(new Set(order).size,order.length);
  entries[j]={f,cell,start,order,siteList,core};
}
const hostData=read('host atlas-data atlas geometry', 'globalThis.host');
const setup=file('explorer.js').split('for (let m=0;m<4;m++)')[0];
Function('AtlasUI','return '+setup+'})();')({sum:a=>a.reduce((s,x)=>s+x,0)});
for(const [key,groups] of Object.entries(atlas)){
  for(const g of groups){
    const mesh=buildSolid({...g,S:[...g.forced,...g.free]});
    register(1,key.replace(',','-'),g.start,g.counts.reduce((s,x)=>s+x,0),mesh,g.free,g);
  }
}
register(1,'bare',1,1,buildSolid({bare:true,D:[]}),[]);
console.log('Dodecahedral blocks',entries.filter(Boolean).length);
const [R,RG,I,IG,BR,BRG,BI,BIG]=read(
  'rot-data rot-index rot-geometry ico-data ico-runs ico-rank ico-patterns ico-geometry br-data br-index br-geometry bi-data bi-index bi-geometry',
  '[RotIndex,RotGeometry,IcoPatterns,IcoGeometry,BrIndex,BrGeometry,BiIndex,BiGeometry]');
const seen={};
for(const [family,J,G] of [[2,R,RG],[3,I,IG],[4,BR,BRG],[5,BI,BIG]]){
  for(const c of J.cores){
    const cell=family===2?c.kind+'-'+c.R.filter(i=>i>=30).length:'';
    const start=family===2?(seen[cell]||0)+1:c.start??c.first;
    if(family===2) seen[cell]=start+c.total-1;
    const all=c.available??J.maskOf(c.contacts);
    register(family,cell,start,c.total??c.types,G.build(c,all),bits(all),c);
  }
  console.log('Family',family,J.cores.length,'blocks');
}
console.log('Remaining',entries.slice(1).reduce((s,x,i)=>s+(x?0:blocks[i].types),0));

// The eight smaller families are cheap to compare map by map. A contiguous
// short table for each block preserves all the viewer's local ordering rules.
function* masks(b) {
  if(b.types===1){yield 0;return;}
  for(const [at,length] of b.chunks) {
    let v=0,shift=0,mask=0;
    for(const byte of zlib.inflateSync(pack.subarray(at,at+length))){
      v|=(byte&127)<<shift;
      if(byte>=128){shift+=7;continue;}
      mask+=v;v=shift=0;yield mask;
    }
    assert.equal(shift,0);
  }
}
const unmatched=new Map();
for(let j=1;j<entries.length;j++) if(!entries[j]){
  const b=blocks[j-1];
  let i=0;
  for(const m of masks(b)){
    const {code}=assemble(b,m);
    assert(!unmatched.has(code));
    unmatched.set(code,[j,i++]);
  }
  assert.equal(i,b.types);
  entries[j]={f:null,ord:Array(i).fill(0)};
}
function record(f,n,mesh){
  const {code}=fromMesh(mesh);
  assert(unmatched.has(code),'Unmatched '+[f,n]);
  const [j,i]=unmatched.get(code);
  unmatched.delete(code);
  const row=entries[j];
  row.f??=f;assert.equal(row.f,f);
  assert(!row.ord[i]);row.ord[i]=n;
}
const labels={6:'wheels',7:'diamonds',8:'one',9:'no-contacts',10:'paths',11:'triangles',12:'prisms',13:'cycles'};
for(const [key,label] of Object.entries(labels)){
  const f=Number(key), before=unmatched.size;
  if(f===9){
    const D=read('no-contacts-data','NoContactsData');
    for(const [i,t] of D.types.entries())record(f,i+1,{faces:t.f.map(([v,angles])=>({v,angles}))});
  }else if(f===12||f===13){
    const D=read(label+'-data',f===12?'PrismData':'CycleData');
    for(const [i,t] of D.types.entries())record(f,i+1,{faces:t.faces.map((v,j)=>({v,angles:t.angles[j]}))});
  }else{
    const name=f===6?'wheel':f===7?'diamond':label;
    const D=read(name+'-data wheel-index','Wheels');
    for(const t of D.templates){
      const data=JSON.parse(file(label+'/'+t.number+'.json'));
      for(let n=t.first;n<t.first+t.size;n++)record(f,n,D.mesh(D.labelled(n),data));
    }
  }
  console.log('Family',f,before-unmatched.size,'types');
  assert.equal(before-unmatched.size,index.families[f].size);
}
assert.equal(unmatched.size,0);

// The viewer rules here are closed under union (paired hits, required hits
// and directed cycle supports). Matching every generator proves inclusion.
// Compare the entire induced permutation group, dropping duplicate actions.
// Equal orbit counts then give a bijection for each complete block.
const [ico,icoRank]=read('ico-data ico-runs ico-rank','[IcoData,IcoRank]');
function checkBlock(e,b) {
  const {f,core:c,siteList:L,order}=e;
  if(!order.length)return;
  const images=order.map(i=>L[i]);
  const atlasAction=[];
  let valid;
  if(f===1){
    const source=hostData.edges;
    const edge=(x,y)=>source.findIndex(([a,b])=>a===x&&b===y||a===y&&b===x);
    for(const id of c.actions){
      const p=hostData.symmetries[id];
      atlasAction.push(images.map(i=>edge(...source[i].map(x=>p[x]))));
    }
    valid=()=>true;
  }else if(f===2||f===4){
    for(const g of c.group)atlasAction.push(images.map(i=>g[i]));
    valid=m=>R.valid(c,m);
  }else{
    const {labels,edges,group}=ico;
    for(const g of group){
      const map=s=>[...s].map(x=>g[labels.indexOf(x)]).sort().join('');
      if(map(c.cut)!==c.cut)continue;
      if(f===5&&!c.bevels.every(edge=>c.bevels.includes(map(edge))))continue;
      atlasAction.push(images.map(i=>edges.indexOf(map(edges[i]))));
    }
    valid=m=>f===5?BI.valid(c,m):icoRank.valid(c,m);
  }
  for(const generator of b.gen){
    const mask=bits(generator).reduce((m,i)=>m|(1<<images[i]),0);
    assert(valid(mask));
  }
  const identity=images.join();
  const assemblyAction=b.group.map(g=>g.map(i=>images[i]).join());
  assert.deepEqual(new Set([identity,...atlasAction.map(p=>p.join())]),new Set(assemblyAction));
}

// A core's viewer order is by size and then by the minimum numeric mask of
// the orbit, with gaps for unavailable sites removed. Build a sparse directory
// counting the first 14 bits (at most) of each size class. The client only
// enumerates a suffix of at most 16 bits, regardless of the total type count.
const digits='0123456789abcdefghijklmnopqrstuv';
function encode(ns) {
  const buf=[];
  for(let n of ns){
    while(n>=128){buf.push((n&127)|128);n>>>=7;}
    buf.push(n);
  }
  return Buffer.from(buf).toString('base64');
}
function table(perm) {
  const t=new Uint32Array(3*1024);
  for(let k=0;k<perm.length;k+=10){
    const base=k/10*1024;
    for(let i=1;i<1<<Math.min(10,perm.length-k);i++)
      t[base+i]=t[base+(i&(i-1))] | 1<<perm[k+31-Math.clz32(i&-i)];
  }
  return t;
}
function row(j,e) {
  const b=blocks[j-1];
  if(e.ord)return [e.f,e.ord.length===1?e.ord[0]:encode(e.ord)];
  checkBlock(e,b);
  const {f,cell,start,order,core}=e;
  const base=cell?index.families[f].cells.find(t=>t[0]===cell)[1]-1:0;
  const result=[f,start+base];
  if(b.types===1)return result;
  const counts=core.counts??core.by_openings;
  assert.equal(counts.reduce((a,b)=>a+b,0),b.types);
  result.push(order.map(i=>digits[i]).join(''),encode(counts.slice(0,order.length)));
  if(order.length<=16)return result;
  const actions=b.group.map(g=>table(g.map(i=>order[i])));
  const bucket=new Map();
  for(const m of masks(b)){
    const a=m&1023,b=1024+((m>>10)&1023),c=2048+(m>>20);
    let first=1<<30;
    for(let i=0;i<actions.length;i++){
      const t=actions[i], x=t[a]|t[b]|t[c];
      if(first>x)first=x;
    }
    const key=R.popcount(first)*16384+(first>>>16);
    bucket.set(key,(bucket.get(key)||0)+1);
  }
  const hist=counts.map(()=>0),data=[];
  let previous=0;
  for(const [key,n] of [...bucket].sort((a,b)=>a[0]-b[0])){
    hist[key>>14]+=n;
    data.push(key-previous,n);previous=key;
  }
  assert.deepEqual(hist,counts);
  result.push(encode(data));
  return result;
}
const rows=entries.map((e,j)=>e?row(j,e):null);
const payload={cells:index.families.slice(1,3).map(x=>x.cells),rows};
console.log('Link data',compact(payload).length,'bytes');

// Check the actual browser API against the published viewer rankers. Use all
// smaller-family entries, then the endpoints and interior samples of every
// other block, rotating the placement by one of its assembly symmetries.
// Translate the old block and mask via the 4,958-core viewer itself.
global.window=globalThis;
window.PPLinks=payload;
for (const script of ['data/hosts','data/catalogue','data/addresses','assembly','links']) {
  require('../site/'+script+'.js');
}
const pages=['','','rotundas','icosahedron','beveled','beveled-cuts','wheels','diamonds','one-diamond','no-contacts','paths','triangles','prisms','cycles'];
let checked=0;
function test(j,m,i){
  const e=entries[j],b=blocks[j-1],{f,cell,start,order,siteList,core}=e;
  b.id=j;
  let expected;
  if(e.ord) expected=e.ord[i];
  else if(cell==='bare')expected=1;
  else {
    const selected=bits(m).map(x=>siteList[order[x]]);
    if(f===1){
      const k=selected.length;
      expected=start+core.counts.slice(0,k).reduce((u,v)=>u+v,0)+locate(core,[...core.forced,...selected]);
    }else{
      const publicMask=selected.reduce((u,v)=>u|(1<<v),0);
      if(f===3)expected=I.number(core.cut,publicMask);
      else if(f===5)expected=BI.number(core.cut,core.bevels,publicMask);
      else {
        const position=R.rank(core,publicMask);
        assert(position>=0);
        expected=start+position;
      }
    }
  }
  const {block,mask}=Assembly.fromAddress(j,m);
  const result=atlasLink(block,mask,b.start+i);
  const ordinal=expected+(cell?index.families[f].cells.find(c=>c[0]===cell)[1]-1:0);
  assert.equal(result.label,'Atlas '+f+'.'+ordinal,'Block '+j+' mask '+m);
  const screen=cell==='bare'?'bare':(cell||'type')+'-'+expected;
  const url='https://alex271828-arch.github.io/parquet-polyhedra/'+(f===1?'':pages[f]+'.html')+'#'+screen;
  assert.equal(result.url,url);
  checked++;
}
async function verify() {
  await Assembly.load();
  for(let j=1;j<entries.length;j++){
    const e=entries[j],b=blocks[j-1];
    if(e.ord){
      let i=0;
      for(const m of masks(b))test(j,m,i++);
      assert.equal(i,b.types);
      continue;
    }
    const sample=new Set([0,b.types-1,Math.floor(b.types/2)]);
    if(b.types<=48)for(let i=0;i<b.types;i++)sample.add(i);
    else for(let i=1;i<9;i++)sample.add(Math.floor(i*b.types/9));
    let i=0;
    for(const m of masks(b)){
      if(sample.has(i)){
        const g=b.group[i%b.group.length];
        test(j,bits(m).reduce((u,v)=>u|(1<<g[v]),0),i);
      }
      i++;
    }
    assert.equal(i,b.types);
  }
  console.log('Verified',checked,'individual links in',blocks.length,'blocks');
  fs.writeFileSync(destination,'window.PPLinks='+compact(payload)+';\n');
}
verify().catch(error=>{ console.error(error); process.exitCode=1; });
