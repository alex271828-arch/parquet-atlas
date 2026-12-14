// Run node research/parquet_prisms_explorer_check.js. Test the same indexing
// and face measurement code the browser uses, including the exported records.
'use strict';
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
const dir=path.resolve(__dirname,'../output/dodecahedral-explorer/dist');
const read=file=>fs.readFileSync(path.join(dir,file),'utf8');
const {P,F}=new Function([read('face-inspector.js'),read('prisms-data.js'),
  read('prisms.js').split('\n(()=>{')[0],'return {P:PrismIndex,F:FaceInspector};'].join('\n'))();
const {types,rows,params,menus,cell,part,model,record,branches}=P;
const expected=fs.readFileSync(path.join(dir,'../../parquet-atlas-remainder/early-passes.csv'),'utf8')
  .trim().split(/\r?\n/).slice(1).map(s=>s.split(','));
assert.equal(types.length,155);
assert.equal(rows.length,16);
assert.equal(new Set(types.map(t=>t.id)).size,155);
assert.equal(new Set(types.map(t=>JSON.stringify([t.seed,t.kind,params(t)]))).size,155);
assert.deepEqual(rows.flatMap(r=>r.cells.flat()),types);
for(const [i,r] of rows.entries()){
  const [name,walls,slabs,bare,total]=expected[i];
  assert.equal(r.name,name);
  assert.deepEqual(r.cells.map(c=>c.length),[+bare,+walls,+slabs]);
  assert.equal(r.all.length,+total);
}
const index=read('prisms.csv').trim().split(/\r?\n/);
assert.equal(index.length,156);
const area=p=>Math.abs(p.reduce((s,[x,y],i)=>{const [a,b]=p[(i+1)%p.length];return s+x*b-y*a;},0))/2;
let faces=0,cycles=0,mixed=0,tiles=0,minSpacing=Infinity;
for(const t of types){
  const list=cell(t);
  for(const state of list){
    // Every address is reachable starting at any model in the same cell.
    let cursor=state;
    for(const [i,[,value]] of params(t).entries()){
      const m=menus(cursor)[i];
      const o=m.options.find(p=>p.value===value);
      assert(o);
      cursor=o.target;
    }
    assert.equal(cursor,t);
    cycles++;
  }
  const json=record(t),csv=index[t.n].split(','),m=model(t),dissected=model(t,true);
  assert.equal(json.mapId,t.id);
  assert.equal(json.familyNumber,t.n);
  assert.equal(json.faces.length,t.faces.length);
  assert.equal(json.vertices.length,t.vertices.length);
  assert.deepEqual(csv.slice(0,4),[String(t.n),t.seed,json.baseWord.join(' '),branches[t.kind]]);
  assert.equal(csv.at(-1),t.id);
  assert.deepEqual(csv.slice(4,9),[t.profile||'',t.ends?.[0]||'',t.ends?.[1]||'',t.pattern||'',t.upper||'']);
  assert.deepEqual(csv.slice(9,12).map(Number),[m.vertices.length,m.vertices.length+m.faces.length-2,m.faces.length]);
  if(t.kind===2){
    const symbol=i=>t.angles[i].every(k=>k===4)?'R':t.faces[i].length===3?'T':'Z';
    assert.equal(t.shrinkingFaces.map(symbol).join(''),t.pattern);
    assert.equal(t.upperFaces.map(symbol).join(''),t.upper);
    assert(t.upper===''||t.pattern==='TTTTTT');
    assert.equal(m.faces.length,14+t.upper.length);
  }
  if(t.kind===1){
    const affected=[...t.groups.flat(),...t.band];
    assert.equal(new Set(affected).size,affected.length);
    assert(!affected.some(i=>i>=m.faces.length||i<2));
    assert(t.groups.flat().every(i=>['A','B'].includes(part(t,i)[0])));
  }
  for(const [i,f] of m.faces.entries()){
    faces++;
    assert.match(f.color,/^#[a-f\d]{6}$/i);
    assert.match(dissected.faces[i].color,/^#[a-f\d]{6}$/i);
    assert.deepEqual(f.v,json.faces[i].v);
    assert.deepEqual(f.angles,json.faces[i].angles);
    const d=F.measure(m,f),layout=F.layout(m,d);
    assert.equal(d.n,f.v.length);
    assert(d.sides.every(x=>x>0));
    assert.equal(d.equiangular,!f.tiles);
    assert.equal(layout.points.length,d.k.length);
    for(let j=0;j<d.n;j++){
      const [x,y]=layout.labels[j],[a,b]=layout.labels[(j+1)%d.n];
      minSpacing=Math.min(minSpacing,Math.hypot(x-a,y-b));
      assert(x>=4&&y>=4&&x<=264&&y<=264);
      assert.equal(d.k[j],f.angles[f.v.indexOf(d.v[j])]);
    }
    if(!f.tiles)continue;
    mixed++;
    assert(!d.name.startsWith('Equiangular'));
    assert.equal(layout.tiles.length,json.faces[i].tiles.length);
    assert(Math.abs(area(layout.points)-layout.tiles.reduce((s,t)=>s+area(t),0))<1e-5);
    for(const p of layout.tiles){
      assert(F.tileColors[p.length]);
      tiles++;
    }
  }
}
assert.deepEqual([faces,mixed,tiles],[2210,858,3755]);
const pages=fs.readdirSync(dir).filter(f=>f.endsWith('.html')&&f!=='classification.html');
assert.equal(pages.length,14);
for(const page of pages){
  const nav=read(page).split('<nav')[1].split('</nav>')[0];
  assert.equal(nav.match(/<a href=/g).length,14);
  assert.equal(nav.match(/href="prisms.html"/g).length,1);
  assert.equal(nav.match(/aria-current="page"/g).length,1);
}
console.log({types:types.length,menuRoutes:cycles,faces,mixed,tiles,minSpacing,pages:pages.length});
