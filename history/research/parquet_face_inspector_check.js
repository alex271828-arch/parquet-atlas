// Intrinsic measurements and dissections. One or more models per core, all
// decorated placement groups and both explicit and recovered angle labels.
'use strict';
const fs=require('node:fs'), path=require('node:path'),assert=require('node:assert/strict');
const dir=path.join(__dirname,'../output/dodecahedral-explorer/dist');
const files=['face-inspector','host','atlas-data','atlas','geometry','ico-data','ico-runs','ico-rank','ico-patterns',
 'ico-geometry','rot-data','rot-index','rot-geometry','br-data','br-index','br-geometry','bi-data','bi-index','bi-geometry','wheel-data','wheel-index'];
const {F,R,G,B,H,I,U,J,K,W}=new Function(files.map(s=>fs.readFileSync(path.join(dir,s+'.js'),'utf8')).join('\n')+
 '\nreturn {F:FaceInspector,R:RotIndex,G:RotGeometry,B:BrIndex,H:BrGeometry,I:IcoPatterns,U:IcoGeometry,J:BiIndex,K:BiGeometry,W:Wheels}')();
const area=ps=>Math.abs(ps.reduce((s,[x,y],i)=>{const [a,b]=ps[(i+1)%ps.length];return s+x*b-y*a;},0))/2;
const sub=(a,b)=>a.map((x,i)=>x-b[i]);
const L=a=>Math.hypot(...a);
const dist=(a,b)=>L(sub(a,b));
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const cos=(a,b,c)=>dot(sub(a,b),sub(c,b))/dist(a,b)/dist(c,b);
let models=0,faces=0,mixed=0,minSpacing=Infinity,thin=Infinity,maxError=0,stats={};
const words=new Set();
function check(m){
 models++;
 for(const f of m.faces){
  const d=F.measure(m,f), {points:p,labels,scale,right}=F.layout(m,d);
  assert.equal(d.v.length,p.length);
  assert(Math.abs(L(right)-1)<1e-8);
  const k=d.n;
  words.add(d.word);
  for(let i=0;i<k;i++){
    const n=(i+1)%k,b=(i+k-1)%k;
    const [a,x,c]=[b,i,n].map(j=>m.vertices[d.v[j]]);
    const want=-Math.cos(2*Math.PI/d.k[i]);
    const err=Math.abs(cos(a,x,c)-want);
    assert(err<1e-6);maxError=Math.max(maxError,err);
    assert(Math.abs((p[n][0]-p[i][0])/scale-dot(sub(c,x),right))<1e-8);
    assert(Math.abs(dist(p[i],p[n])/scale-d.sides[i])<1e-6);
    assert(labels[i].every(x=>x>4&&x<264));
    minSpacing=Math.min(minSpacing,dist(labels[i],labels[n]));
    thin=Math.min(thin,dist(p[i],p[n]));
  }
  faces++;
  if(d.equiangular)continue;
  assert(['B','A','Z'].includes(d.family));mixed++;
  stats[d.word+(d.simple?' special':'')]=(stats[d.word+(d.simple?' special':'')]||0)+1;
  for(const r of [.1,.33,.48]){
    const {triangles,middle}=F.dissect(d,p,r);
    for(const [a,b,c] of triangles){
      assert(Math.abs(dist(a,b)-dist(a,c))<1e-5);
      assert(Math.abs(dist(a,b)-dist(b,c))<1e-5);
    }
    if(!d.simple){
      assert.equal(middle.length,6);
      for(let j=0;j<6;j++)assert(Math.abs(cos(middle[(j+5)%6],middle[j],middle[(j+1)%6])+.5)<1e-5);
    }
    assert(Math.abs(triangles.reduce((s,t)=>s+area(t),area(middle))-area(p))<1e-4);
  }
 }
}
const {mask,ref}=I.lookup(4726561),sample=U.build(I.placement(ref.cut).core,mask);
const hit=F.measure(sample,sample.faces.find(x=>x.triangle==='248'));
assert.equal(hit.word,'36666');
assert.deepEqual(hit.v,[15,27,28,18,17]);
assert.deepEqual(hit.sides.map(l=>+(l/hit.shortest).toFixed(5)),[3.35619,1.03877,2.35619,1,3.39496]);
console.log('Example',hit);check(sample);
check(buildSolid({D:[],bare:true}));
for(const g of Object.values(atlas).flat()){
 for(const free of [[],g.free,g.free.filter((_,i)=>i%2)])check(buildSolid({...g,S:g.forced.concat(free)}));
}
console.log('Dodecahedral',models,faces);
for(const [coreList,geo] of [[R.cores,G],[B.cores,H]]){
 for(const c of coreList)for(const m of new Set([c.available,0])){
    if(R.valid(c,m))check(geo.build(c,m));
 }
 console.log('Rotundas',models,faces);
}
for(const [index,geo] of [[I,U],[J,K]]){
 for(const c of index.cores){
    const m=index.maskOf(c.contacts);
    check(geo.build(c,m));
    if(m && c.by_openings[0])check(geo.build(c,0));
 }
 console.log('Cuts',models,faces);
}
for(const t of W.templates){
 const data=JSON.parse(fs.readFileSync(path.join(dir,'wheels/'+t.number+'.json')));
 for(const c of t.cores)for(const n of new Set([c.first,c.first+c.masks.length-1]))check(W.mesh(W.types[n],data));
}
console.log('Through pentagonal wheels',models,faces);
for(const [index,folder,total] of [['diamond-data','diamonds',13384],['one-data','one',4185],['paths-data','paths',1566],['triangles-data','triangles',218]]){
 const D=new Function([index,'wheel-index'].map(s=>fs.readFileSync(path.join(dir,s+'.js'),'utf8')).join('\n')+
  '\nreturn Wheels')();
 const start=models,initialFaces=faces;
 for(const t of D.templates){
  const data=JSON.parse(fs.readFileSync(path.join(dir,folder,t.number+'.json')));
  for(let n=t.first;n<t.first+t.size;n++)check(D.mesh(D.types[n],data));
 }
 assert.equal(models-start,total);
 console.log(folder,models-start,'models,',faces-initialFaces,'faces');
}
console.log({models,faces,mixed,words,minSpacing,thin,maxError,stats});
{
 const pack=new Function(fs.readFileSync(dir+'/no-contacts-data.js','utf8')+'\nreturn NoContactsData;')();
 const start=models,initialFaces=faces;
 for(const t of pack.types){
   const model={vertices:t.v,faces:t.f.map(([v,angles])=>({v,angles}))};
   check(model);
   for(const f of model.faces)if(f.v.length>=8){
     const n=f.v.length,word=({8:'8⁸',10:'10¹⁰',12:'12¹²',16:'16¹⁶',20:'20²⁰'})[n];
     assert.equal(F.measure(model,f).word,word);
   }
 }
 assert.equal(models-start,2257);
 assert.equal(faces-initialFaces,35195);
 console.log('No pentagon contacts',models-start,faces-initialFaces,'faces');
}
