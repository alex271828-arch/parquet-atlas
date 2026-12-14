// Exercise every family, template, pattern and rectangle route of the final page.
'use strict';
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
const dir=path.resolve(__dirname,'../output/dodecahedral-explorer/dist');
const read=file=>fs.readFileSync(path.join(dir,file),'utf8');
const {C,F}=new Function([read('face-inspector.js'),read('cycles-data.js'),
 read('cycles.js').split('\n(()=>{')[0],'return {C:CycleIndex,F:FaceInspector};'].join('\n'))();
const {types,templates,graphs,group,form,batch,model,record,choices}=C;
const csv=read('cycles.csv').trim().split('\n').slice(1);
assert.equal(types.length,53);
assert.equal(templates.length,12);
assert.equal(new Set(types.map(t=>t.id)).size,53);
assert.deepEqual(graphs.map((_,i)=>types.filter(t=>t.shape===i+18).length),[37,1,10,2,3]);
assert.equal(csv.length,types.length);
let orbits=0,paths=0,faces=0,mixed=0,min=Infinity;
for(const f of templates){
 const words=batch(f).flatMap(t=>t.equivalent);
 assert.equal(words.length,new Set(words).size);
 orbits+=words.length;
 assert.equal(f.sites.length,batch(f)[0].pattern.length);
 for(const x of batch(f)){
  assert.equal(form(x),f);
  assert.equal(x.n,types.indexOf(x)+1);
  assert.equal(group(x).includes(f),true);
  assert.equal(csv[x.n-1].split(',').at(-1),x.id);
  assert.equal(x.pattern,csv[x.n-1].split(',')[3]);
  const obj=model(x),data=record(x);
  assert.equal(data.mapId,x.id);
  for(const [i,face] of obj.faces.entries()){
    assert.equal(face.parent,data.faces[i].templateFace);
    assert(face.color);
    const d=F.measure(obj,face);
    const {labels}=F.layout(obj,d);
    for(let a=0;a<labels.length;a++)for(let b=0;b<a;b++){
      min=Math.min(min,Math.hypot(...labels[a].map((v,j)=>v-labels[b][j])));
    }
    assert(F.tiling(obj,face).pieces.every(p=>F.tileColors[p.length]));
    if(!d.equiangular)mixed++;
    faces++;
  }
  for(const y of batch(f)){
   let current=x;
   for(const [i,k] of [...y.pattern].entries()){
    const option=choices(current,i).find(o=>o.value===k);
    assert(option);
    current=option.target;
    assert.equal(current.pattern.slice(0,i+1),y.pattern.slice(0,i+1));
   }
   assert.equal(current,y);
   paths++;
  }
 }
}
assert.equal(orbits,78);
assert.equal(faces,903);
const pages=fs.readdirSync(dir).filter(p=>p.endsWith('.html')&&p!=='classification.html');
assert.equal(pages.length,14);
for(const page of pages){
 const html=read(page),nav=html.split('<nav')[1].split('</nav>')[0];
 const links=[...nav.matchAll(/<a href="([^"]+)"([^>]*)>/g)].map(([,url,attrs])=>[url==='./'?'index.html':url,attrs]);
 assert.deepEqual(links.map(([k])=>k).sort(),[...pages].sort());
 assert.deepEqual(links.filter(([,s])=>s.includes('aria-current')).map(([k])=>k),[page]);
 for(const [,file] of html.matchAll(/(?:src|href)="([^"?]+\.(?:js|css))/g))assert(fs.existsSync(path.join(dir,file)));
}
console.log({models:types.length,orbits,paths,faces,mixed,min,pages:pages.length});
