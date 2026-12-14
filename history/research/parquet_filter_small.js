// Run node research/parquet_filter_small.js from the CRP project.
// Each Uint32LE describes one Atlas type in native one-based rank order.
// Bit i denotes at least one face whose cyclic angle word is pass i, taking
// rotations and reflections. Icons are orthogonal projections of real faces,
// indexed in exact word order, centred in the unit square with SVG y down.
'use strict';
const fs=require('node:fs'), path=require('node:path'), assert=require('node:assert/strict');
const {createHash}=require('node:crypto');
const root=path.resolve(__dirname,'..');
const tmp=path.join(root,'tmp'), dist=path.join(root,'output','dodecahedral-explorer','dist');
const text=(dir,file)=>fs.readFileSync(path.join(dir,file),'utf8');
const data=file=>JSON.parse(text(tmp,file+'.json'));
const census=data('final-pass'), {angle_words:words,passes}=census;
const audit=data('final-small');
const labels={6:'wheels',7:'diamonds',8:'one',9:'no-contacts',10:'paths',11:'triangles',12:'prisms',13:'cycles'};
const read=(name,...files)=>new Function(files.map(f=>text(dist,f+'.js')).join('\n;\n')+'\nreturn '+name+';')();
const digest=ids=>createHash('sha256').update([...ids].sort().join('\n')+'\n','ascii').digest('hex');
assert.equal(words.length,28);
const index=new Map();
for(const [i,w] of words.entries()){
  const n=w.length;
  for(const dir of [1,-1])for(let start=0;start<n;++start){
    // order[j] is the viewer vertex whose angle must be w[j].
    const order=w.map((_,j)=>(start+j*dir+n)%n);
    const observed=[];
    order.forEach((v,j)=>observed[v]=w[j]);
    const key=observed.join(',');
    if(index.has(key))assert.equal(index.get(key).i,i);
    else index.set(key,{i,order});
  }
}
const sub=(a,b)=>a.map((x,i)=>x-b[i]);
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const unit=v=>{const n=Math.hypot(...v);assert(n>1e-10);return v.map(x=>x/n);};
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const examples=words.map(()=>null), freq=words.map(()=>0);
let maxError=0, faceCount=0;
function inspect(vertices,{v,angles},source){
  ++faceCount;
  const key=angles.join(','), match=index.get(key);
  assert(match,'Unexpected word '+key+' at '+source);
  const {i,order}=match, w=words[i], n=w.length;
  assert.equal(n,v.length);
  const points=order.map(j=>vertices[v[j]]);
  const sides=points.map((p,j)=>sub(points[(j+1)%n],p));
  const lengths=sides.map(s=>Math.hypot(...s));
  const longest=Math.max(...lengths), shortest=Math.min(...lengths);
  assert(shortest>1e-10);
  for(let j=0;j<n;j++){
    const k=(j+n-1)%n;
    const error=Math.abs(dot(sides[k],sides[j])/(lengths[k]*lengths[j])-Math.cos(2*Math.PI/w[j]));
    maxError=Math.max(error,maxError);
    assert(error<1e-6,'Wrong angle at '+source+' for '+key+' error '+error);
  }
  // Prefer legible faces with balanced sides. Give a rectangle a slightly
  // elongated silhouette. Never alter the proportions of the selected face.
  const ratio=shortest/longest;
  const score=passes[i]==='C4'?-Math.abs(ratio-2/3):ratio;
  if(!examples[i]||score>examples[i].score+1e-8){
    let j=lengths.findIndex(d=>d>longest*(1-1e-7));
    if(n%2===1&&w.every(x=>x===n))j=(n-1)/2;
    if(passes[i]==='B')j=2;
    if(passes[i]==='Z')j=0;
    const x=unit(sides[j]), normal=unit(cross(x,sides[(j+1)%n])), y=cross(x,normal);
    const xy=points.map(p=>[dot(p,x),dot(p,y)]);
    const bounds=[0,1].map(k=>{
      const values=xy.map(p=>p[k]), lo=Math.min(...values),hi=Math.max(...values);
      return {mid:(lo+hi)/2,span:hi-lo};
    });
    const scale=Math.max(...bounds.map(b=>b.span));
    const icon=xy.map(p=>p.map((a,k)=>+(0.5+(a-bounds[k].mid)/scale).toFixed(10)));
    examples[i]={icon,score,source};
  }
  return 1<<i;
}

const ids=new Set(), files=[];
for(const [family,label] of Object.entries(labels)){
  const f=+family, total=census.row_totals[f-1];
  const buf=Buffer.alloc(total*4), counts=words.map(()=>0), seen=[];
  function emit(n,id,pass,mesh){
    assert.equal(n,seen.length+1);
    assert(!ids.has(id));
    ids.add(id);
    seen.push(id);
    let mask=0;
    for(const [j,face] of mesh.faces.entries())mask|=inspect(mesh.vertices,face,f+'/'+n+'/'+(j+1));
    assert(mask>0);
    const owner=31-Math.clz32(mask&-mask);
    assert.equal(passes[owner],pass,f+'/'+n+' first face');
    ++counts[owner];
    for(let k=0;k<words.length;++k)if(mask&(1<<k))++freq[k];
    buf.writeUInt32LE(mask,(n-1)*4);
  }
  if(f===9){
    const D=read('NoContactsData','no-contacts-data');
    for(const [i,t] of D.types.entries())emit(i+1,t.id,t.pass,
      {vertices:t.v,faces:t.f.map(([v,angles])=>({v,angles}))});
  }else if(f===12||f===13){
    const D=f===12?read('PrismData','prisms-data'):read('CycleData','cycles-data');
    for(const [i,t] of D.types.entries())emit(i+1,t.id,f===12?t.seed:t.sector,
      {vertices:t.vertices,faces:t.faces.map((v,j)=>({v,angles:t.angles[j]}))});
  }else{
    const file=f===6?'wheel':f===7?'diamond':label;
    const D=read('Wheels',file+'-data','wheel-index');
    for(const t of D.templates){
      const details=JSON.parse(text(dist,label+'/'+t.number+'.json'));
      for(let n=t.first;n<t.first+t.size;++n){
        const s=D.labelled(n);
        assert(s.n===n&&s.t===t);
        const [id,pass]=details[s.c.index].info[s.idx];
        emit(n,id,pass,D.mesh(s,details));
      }
    }
  }
  assert.equal(total,seen.length);
  assert.equal(digest(seen),audit.families[label].sorted_id_lines_sha256);
  assert.deepEqual(counts,census.rows[f-1]);
  files.push([path.join(tmp,'filter-'+f+'.bin'),buf]);
  console.log(label,total,'verified types,',new Set(new Uint32Array(buf.buffer,buf.byteOffset,total)).size,'distinct masks');
}
assert.equal(ids.size,56142);
assert.equal(digest(ids),audit.sorted_id_lines_sha256);
for(const [i,{icon,source}] of examples.entries()){
  // Recheck the serialized drawing itself, independently of the 3-D labels.
  const w=words[i], n=w.length;
  const sides=icon.map((p,j)=>unit(sub(icon[(j+1)%n],p)));
  for(let j=0;j<n;++j){
    const p=sides[(j+n-1)%n],q=sides[j];
    assert(p[0]*q[1]-p[1]*q[0]<0);
    assert(Math.abs(dot(p,q)-Math.cos(2*Math.PI/w[j]))<1e-6);
  }
  console.log(i,passes[i],freq[i],'types, icon family/type/face',source);
}
for(const [dest,buf] of files)fs.writeFileSync(dest,buf);
fs.writeFileSync(path.join(tmp,'filter-shapes.json'),JSON.stringify(examples.map(e=>e.icon))+'\n');
console.log(faceCount,'faces checked, worst cosine error',maxError);
