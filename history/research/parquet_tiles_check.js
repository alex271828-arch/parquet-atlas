// Run node research/parquet_tiles_check.js. Use the same maps and geometric
// builders as each page. Check the 3D tilings against the planar inspector.
'use strict';
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
const dir=path.resolve(__dirname,'../output/dodecahedral-explorer/dist');
const read=file=>fs.readFileSync(path.join(dir,file),'utf8');
const load=(scripts,out)=>new Function(scripts.map(s=>read(s+'.js')).join('\n')+'\nreturn '+out)();
const {F,R,G,B,H,I,U,J,K}=load(['face-inspector','host','atlas-data','atlas','geometry',
  'rot-data','rot-index','rot-geometry','br-data','br-index','br-geometry',
  'ico-data','ico-runs','ico-rank','ico-patterns','ico-geometry','bi-data','bi-index','bi-geometry'],
  '{F:FaceInspector,R:RotIndex,G:RotGeometry,B:BrIndex,H:BrGeometry,I:IcoPatterns,U:IcoGeometry,J:BiIndex,K:BiGeometry}');
assert.equal(typeof F.tiling,'function');
const sub=(p,q)=>[p[0]-q[0],p[1]-q[1],p[2]-q[2]];
const dot=(p,q)=>p[0]*q[0]+p[1]*q[1]+p[2]*q[2];
const cross=(p,q)=>[p[1]*q[2]-p[2]*q[1],p[2]*q[0]-p[0]*q[2],p[0]*q[1]-p[1]*q[0]];
const norm=p=>Math.sqrt(dot(p,p));
const unit=p=>{const s=norm(p);assert(s>0);return p.map(v=>v/s);};
const area=poly=>Math.abs(poly.reduce((a,[x,y],i)=>{
  const [u,v]=poly[(i+1)%poly.length];return a+x*v-y*u;
},0)/2);
const turn=(a,b,c)=>(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
const near=(p,q)=>Math.abs(p[0]-q[0])+Math.abs(p[1]-q[1])<1e-5;
const match=(p,q)=>p.length===q.length&&p.every(x=>q.some(y=>near(x,y)));

// A supporting line of one convex tile must separate it from the other.
// If one tile overlaps another, equality of the summed areas is insufficient.
function separated(a,b){
  return a.some((p,i)=>{
    const q=a[(i+1)%a.length],sign=Math.sign(turn(p,q,a[(i+2)%a.length]));
    return b.every(r=>turn(p,q,r)*sign<=1e-6);
  });
}
function inside(poly,x){
  return poly.every((p,i)=>{
    const q=poly[(i+1)%poly.length];
    return turn(p,q,x)*Math.sign(turn(p,q,poly[(i+2)%poly.length]))>=-1e-6;
  });
}
let models=0,faces=0,mixed=0,tiles=0,stored=0,maxAreaError=0,maxPlaneError=0,maxAngleError=0;
const kinds=new Set(),families={},sizes=new Set(),generationMS=[];
function verify(m,f,partition){
  const {pieces:actual,seams}=partition;
  const d=F.measure(m,f);
  assert.equal(partition,F.tiling(m,f),'Viewer should reuse the same pieces across redraws');
  const {points,scale,right,tiles:precomputed}=F.layout(m,d);
  const base=d.v.map(j=>m.vertices[j]);
  const normal=unit(cross(sub(base[1],base[0]),sub(base[2],base[0])));
  const up=cross(normal,right);
  const project=p=>{
    assert(p.length===3&&p.every(Number.isFinite));
    const rel=sub(p,base[0]),off=Math.abs(dot(normal,rel));
    maxPlaneError=Math.max(maxPlaneError,off);assert(off*scale<1e-5);
    return [points[0][0]+scale*dot(right,rel),points[0][1]-scale*dot(up,rel)];
  };
  let expected;
  if(f.tiles){
    stored++;
    expected=precomputed;
  }else if(d.equiangular)expected=[points];
  else{
    const {middle,triangles,seams:expectedCuts}=F.dissect(d,points,.33);
    assert.equal(seams.length,expectedCuts.length);
    for(const [i,cut] of seams.entries())assert(match(cut.map(project),expectedCuts[i]));
    expected=middle.length?[middle,...triangles]:triangles;
    kinds.add(d.word+(d.simple?' simple':''));
  }
  faces++;if(!d.equiangular)mixed++;
  assert.equal(actual.length,expected.length);
  const seen=[];
  for(const poly of actual){
    tiles++;sizes.add(poly.length);
    assert.match(F.tileColors[poly.length],/^#[a-f0-9]{6}$/i);
    assert(poly.length>=3);
    const p=poly.map(project),index=expected.findIndex(q=>match(p,q));
    assert(index!==-1,'3D tile differs from face inspector');
    expected.splice(index,1);
    const n=poly.length,want=-Math.cos(2*Math.PI/n);
    for(let i=0;i<n;i++){
      const a=unit(sub(poly[(i+n-1)%n],poly[i])),b=unit(sub(poly[(i+1)%n],poly[i]));
      const e=Math.abs(dot(a,b)-want);
      maxAngleError=Math.max(maxAngleError,e);assert(e<1e-6);
    }
    assert(area(p)>1e-8&&p.every(x=>inside(p,x)),'Nonconvex or degenerate tile');
    if(!d.equiangular){
      assert(p.every(x=>inside(points,x)),'Tile outside face');
      assert(seen.every(q=>separated(p,q)||separated(q,p)),'Tiles overlap');
    }
    seen.push(p);
  }
  const error=Math.abs(seen.reduce((s,p)=>s+area(p),0)/area(points)-1);
  maxAreaError=Math.max(maxAreaError,error);assert(error<1e-6);
}
function check(family,m){
  models++;families[family]=(families[family]||0)+1;
  // Time just the first request per face. Exclude model construction,
  // verification, projection and rendering from the timings.
  const start=performance.now();
  const pieces=m.faces.map(f=>F.tiling(m,f));
  generationMS.push(performance.now()-start);
  for(const [i,f] of m.faces.entries()){
    try{verify(m,f,pieces[i]);}
    catch(e){console.error({family,model:families[family],face:i,word:F.measure(m,f).word});throw e;}
  }
}

// Cover each decorated placement and each rotunda and icosahedral core.
check('dodecahedra',buildSolid({D:[],bare:true}));
for(const g of Object.values(atlas).flat()){
  for(const free of [[],g.free,g.free.filter((_,i)=>i%2)])
    check('dodecahedra',buildSolid({...g,S:g.forced.concat(free)}));
}
for(const [name,index,geo] of [['rotundas',R,G],['beveled rotundas',B,H]]){
  for(const c of index.cores)for(const m of new Set([c.available,0])){
    if(R.valid(c,m))check(name,geo.build(c,m));
  }
}
for(const [name,index,geo] of [['icosahedron',I,U],['beveled cuts',J,K]]){
  for(const c of index.cores){
    const m=index.maskOf(c.contacts);
    check(name,geo.build(c,m));
    if(m&&c.by_openings[0])check(name,geo.build(c,0));
  }
}
const {mask,ref}=I.lookup(4726561),sample=U.build(I.placement(ref.cut).core,mask);
check('icosahedron',sample);
assert.deepEqual(F.tiling(sample,sample.faces.find(f=>f.triangle==='248')).pieces.map(p=>p.length).sort(),[3,6]);

// Cover the first and last opening pattern of every wheel core, and every
// type of the smaller families. The data packs are already on disk.
for(const [index,folder] of [['wheel','wheels'],['diamond','diamonds'],['one','one'],['paths','paths'],['triangles','triangles']]){
  const W=load([index+'-data','wheel-index'],'Wheels');
  for(const t of W.templates){
    const data=JSON.parse(read(folder+'/'+t.number+'.json'));
    for(const c of t.cores){
      const last=c.first+c.masks.length-1;
      for(let i=c.first;i<=last;i++)
        if(folder!=='wheels'||i===c.first||i===last)check(folder,W.mesh(W.types[i],data));
    }
  }
}
for(const t of load(['no-contacts-data'],'NoContactsData.types')){
  check('no contacts',{vertices:t.v,faces:t.f.map(([v,angles])=>({v,angles}))});
}
for(const t of load(['prisms-data'],'PrismData.types')){
  check('prisms',{vertices:t.vertices,faces:t.faces.map((v,i)=>({v,angles:t.angles[i],tiles:t.tiles[i]}))});
}
assert.equal(families.prisms,155);
assert.equal(stored,858);
for(const t of load(['cycles-data'],'CycleData.types')){
  check('cycles',{vertices:t.vertices,faces:t.faces.map((v,i)=>({v,angles:t.angles[i]}))});
}
assert.equal(families.cycles,53);
assert.equal(Object.keys(families).length,13);
assert.deepEqual([...kinds].sort(),['3366','3366 simple','3636','3636 simple','36666']);
generationMS.sort((a,b)=>a-b);
console.log({families,models,faces,mixed,tiles,stored,sizes,maxAreaError,maxAngleError,maxPlaneError,
  medianGenerationMS:generationMS[Math.floor(models/2)],p95GenerationMS:generationMS[Math.floor(models*.95)]});
