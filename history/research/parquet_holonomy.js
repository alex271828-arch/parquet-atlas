// node research/parquet_holonomy.js [output-directory]
// Curvature partitions of the finite Parquet Atlas. Input: shipped Atlas JS and JSON.
// The catalogue supplies admissibility and orbit counts. No private tables are needed.
'use strict';
const fs=require('node:fs'), path=require('node:path'), assert=require('node:assert/strict');
const root=path.resolve(__dirname,'..'), dist=path.join(root,'output/dodecahedral-explorer/dist');
const out=path.resolve(process.argv[2]||path.join(root,'output/parquet-holonomy'));
const read=f=>fs.readFileSync(path.join(dist,f),'utf8');
const load=(names,result)=>new Function(names.split(' ').map(n=>read(n+'.js')).join('\n;\n')+'\n;return '+result)();
const totals=[22965305,17463561,10378824,1361433,1094453,34324,13384,4185,2257,1566,218,155,53];
const sum=a=>a.reduce((x,y)=>x+y,0);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const unit=240; // common denominator of 1/2 - 1/k for the 28 face words
const groups=new Map();
// Yu and Zheng, arXiv:2411.09682, section 2.3, Table 2 and Remark 9.1.
const exceptional=new Set([
  '12|1.3.5.5.5.5','12|1.3.5.5.10','10|1.1.4.7.7','12|1.2.7.7.7',
  '14|3.3.4.9.9','15|2.4.8.8.8','18|4.5.5.11.11','21|4.8.10.10.10',
  '24|5.10.11.11.11','30|7.13.13.13.14'
]);
const special=[];
const six=[];
// For order 6, audit the two direction classes and find the dimension of
// each rational length system by fraction-free row reduction.
function rank(A){
  const B=A.map(r=>r.map(x=>BigInt(x)));
  let k=0;
  for(let j=0;j<A[0].length&&k<A.length;j++){
    let p=k;
    while(p<B.length&&!B[p][j])p++;
    if(p===B.length)continue;
    [B[k],B[p]]=[B[p],B[k]];
    for(let i=k+1;i<B.length;i++)if(B[i][j]){
      const a=B[k][j], b=B[i][j];
      B[i]=B[i].map((x,m)=>a*x-b*B[k][m]);
    }
    k++;
  }
  return k;
}
function auditSix(loc,{faces}){
  const edges=new Map(), equations=[], graph=[], incidence=[];
  for(const {v,angles} of faces){
    const e=v.map((x,i)=>{
      const y=v[(i+1)%v.length], key=Math.min(x,y)+'-'+Math.max(x,y);
      if(!edges.has(key)){edges.set(key,edges.size);graph.push([]);incidence.push(0)}
      incidence[edges.get(key)]++;
      return edges.get(key);
    });
    const square=angles.every(k=>k===4);
    assert(square?e.length===4:angles.every(k=>k===3||k===6));
    const dir=square?[[1,0],[0,1],[-1,0],[0,-1]]:[[1,0],[0,1],[-1,1],[-1,0],[0,-1],[1,-1]];
    let a=0; const row=[[],[]];
    for(let i=0;i<e.length;i++){
      for(let j=0;j<2;j++)if(dir[a][j])row[j].push([e[i],dir[a][j]]);
      graph[e[i]].push([e[(i+1)%e.length],Number(square)]);
      a=(a+dir.length/angles[(i+1)%e.length])%dir.length;
    }
    assert.equal(a,0);
    equations.push(...row);
  }
  assert(incidence.every(n=>n===2));
  const color=[0], stack=[0];
  while(stack.length){
    const i=stack.pop();
    for(const [j,d] of graph[i]){
      if(color[j]===undefined){color[j]=color[i]^d;stack.push(j)}
      else assert.equal(color[j],color[i]^d);
    }
  }
  assert.equal(Object.keys(color).length,edges.size);
  assert(equations.every(r=>r.every(([i])=>color[i]===color[r[0][0]])));
  const dim=[0,1].map(c=>{
    const E=color.flatMap((u,i)=>u===c?[i]:[]);
    const M=equations.map(r=>E.map(i=>new Map(r).get(i)||0));
    return E.length-rank(M);
  });
  assert(dim.every((n,i)=>n>0||!color.includes(i)));
  six.push([loc,edges.size,faces.filter(f=>f.angles[0]===4).length,...dim,sum(dim)-1]);
}
function monodromy(d,a,key){
  if(a.length===4){assert.equal(key,'2|1.1.1.1');return 'Legendre'}
  assert(a.length>=5);
  if(exceptional.has(key))return 'exceptional';
  for(let i=0;i<a.length;i++)for(let j=0;j<i;j++){
    const left=d-a[i]-a[j];
    if(left>0&&(a[i]===a[j]?2*d:d)%left!==0)return 'nondiscrete';
  }
  return 'half-integral';
}
function deficit({vertices:V,faces:F}){
  const h=V.map(()=>unit);
  for(const {v,angles} of F){
    assert.equal(angles.length,v.length);
    const corners=angles.map(k=>unit/2-unit/k);
    assert(corners.every(x=>Number.isInteger(x)&&x>0));
    assert.equal(sum(corners),unit*(v.length-2)/2);
    v.forEach((i,j)=>{h[i]-=corners[j]});
  }
  assert(h.every(x=>x>0&&x<unit)); assert.equal(sum(h),2*unit);
  return h;
}
function enter(f,h,n,loc){
  assert(n>0);assert.equal(sum(h),2*unit);
  const d=h.reduce(gcd,unit), k=unit/d;
  const orders=h.map(x=>x/d).sort((a,b)=>a-b);
  const key=k+'|'+orders.join('.');
  if(!groups.has(key)){
    const spectrum=new Map();
    for(const i of orders)spectrum.set(i,(spectrum.get(i)||0)+1);
    const genus=1-k+sum(orders.map(i=>k-gcd(k,i)))/2;
    assert(Number.isInteger(genus)&&genus>0);
    assert.equal(sum(orders.map(i=>k-i-gcd(k,i))),2*genus-2);
    const spectrumText=[...spectrum].map(([m,t])=>m+'^'+t).join(' ');
    const counts=Array(13).fill(0);
    groups.set(key,{k,genus,r:orders.length,spectrumText,counts,loc,test:monodromy(k,orders,key)});
  }
  groups.get(key).counts[f-1]+=n;
  const g=groups.get(key);
  if(g.test!=='nondiscrete'){
    assert.equal(n,1);
    special.push([f,loc,k,g.r,g.genus,g.spectrumText,g.test]);
  }
}
const sorted=h=>h.slice().sort((a,b)=>a-b);
function dodeca(){
  load('host atlas-data atlas geometry','null');
  function measured(rec){
    const M=buildSolid(rec);
    for(const face of M.faces){
      const pts=face.v.map(i=>M.vertices[i]);
      const vec=(i,j)=>pts[(i+pts.length)%pts.length].map((x,k)=>x-pts[j][k]);
      face.angles=pts.map((_,i)=>{
        const u=vec(i-1,i),v=vec(i+1,i),cos=sum(u.map((x,k)=>x*v[k]))/Math.hypot(...u)/Math.hypot(...v);
        const k=2*Math.PI/(Math.PI-Math.acos(cos)), label=Math.round(k);
        assert(Math.abs(k-label)<1e-6&&[3,4,5,6,10].includes(label));
        return label;
      });
    }
    return deficit(M);
  }
  enter(1,measured({D:[],bare:true}),1,'index.html#bare');
  for(const [key,placements] of Object.entries(atlas)){
    let id=1;
    for(const g of placements){
      const h=measured({...g,S:g.forced});
      // A free bevel cuts two 3.10.10 corners into four 4.6.10 corners.
      // Distinct free edges use disjoint corner sets.
      for(const e of g.free)assert(host.edges[e].every(x=>!g.U.includes(x)&&!g.D.includes(x)));
      for(const [j,n] of g.counts.entries())if(n){
        const a=h.slice();
        for(let i=0;i<2*j;i++){const p=a.indexOf(unit/30);assert(p>=0);a[p]=unit/60;a.push(unit/60)}
        assert.deepEqual(sorted(a),sorted(measured({...g,S:bevels(g,j,0)})));
        enter(1,a,n,'index.html#'+key.replace(',','-')+'-'+id);
        id+=n;
      }
    }
  }
}
function large(){
  const assets='rot-data rot-index rot-geometry ico-data ico-runs ico-rank ico-patterns ico-geometry br-data br-index br-geometry bi-data bi-index bi-geometry';
  const [R,RG,I,IG,BR,BRG,BI,BIG]=load(assets,'[RotIndex,RotGeometry,IcoPatterns,IcoGeometry,BrIndex,BrGeometry,BiIndex,BiGeometry]');
  for(const [num,defects] of [[1,[[6,12]]],[81572,[[30,33],[15,6],[6,3]]],[4208103,[[30,6],[15,27]]],[4208104,[[30,6],[15,27]]]]){
    const {ref:core,mask}=I.lookup(num), mesh=IG.build(core,mask);
    assert.deepEqual(sorted(deficit(mesh)),sorted(defects.flatMap(([d,m])=>Array(m).fill(unit/d))));
    if(num===1)auditSix('icosahedron.html#type-1',mesh);
  }
  const offsets={};
  for(const [f,index,G,page] of [[2,R,RG,'rotundas'],[3,I,IG,'icosahedron'],[4,BR,BRG,'beveled'],[5,BI,BIG,'beveled-cuts']]){
    for(const c of index.cores){
      const rot=f===2||f===4,counts=rot?c.counts:c.by_openings;
      const full=rot?c.available:index.maskOf(c.contacts);
      const top=G.build(c,full), h=deficit(top), sites=top.opened;
      const m=sites.length, t=new Set(sites.flatMap(e=>e.v));
      assert.equal(t.size,2*m);assert.equal(m,rot?c.sites.length:c.contacts.length);
      assert.equal(counts[m],1);
      assert([...t].every(v=>h[v]===unit/30));
      const rem=h.filter((_,v)=>!t.has(v));
      const cell=c.kind+'-'+(rot?c.R.filter(v=>v>=30).length:0);
      let rank=0;
      for(const [j,n] of counts.entries()) if(n){
        // A closed contact replaces two 5.6.6 corners by one 3.5.3.5 corner.
        const a=rem.concat(Array(m-j).fill(unit/15),Array(2*j).fill(unit/30));
        const ordinal=f===2?(offsets[cell]||0)+rank+1:(f===4?c.start:c.first)+rank;
        if(j===counts.findIndex(Boolean)&&j!==m){
          const mask=rot?R.masks(c)[rank]:index.lookup(ordinal).mask;
          assert.deepEqual(sorted(a),sorted(deficit(G.build(c,mask))));
        }
        enter(f,a,n,page+'.html#'+(f===2?cell+'-':'type-')+ordinal);rank+=n;
      }
      assert.equal(rank,rot?c.total:c.types);
      if(f===2)offsets[cell]=(offsets[cell]||0)+rank;
    }
  }
}

function small(){
  for(const [f,page] of [[6,'wheels'],[7,'diamonds'],[8,'one'],[9,'no-contacts'],[10,'paths'],[11,'triangles'],[12,'prisms'],[13,'cycles']]){
    const emit=(i,b)=>{
      const h=deficit(b), loc=(f===8?'one-diamond':page)+'.html#type-'+i;
      enter(f,h,1,loc);
      if(unit/h.reduce(gcd,unit)===6)auditSix(loc,b);
      if(f===9&&i===663)assert.deepEqual(b.faces.map(q=>q.angles.join('')).sort(),['333','333','333','333','4444']);
    };
    if(f===9){
      const D=load('no-contacts-data','NoContactsData');
      D.types.forEach((t,i)=>emit(i+1,{vertices:t.v,faces:t.f.map(([v,angles])=>({v,angles}))}));
    }else if(f===12||f===13){
      const D=load(page+'-data',f===12?'PrismData':'CycleData');
      D.types.forEach((t,i)=>emit(i+1,{vertices:t.vertices,faces:t.faces.map((v,j)=>({v,angles:t.angles[j]}))}));
    }else{
      const file=f===6?'wheel':f===7?'diamond':page;
      const D=load(file+'-data wheel-index','Wheels');
      for(const t of D.templates){
        const details=JSON.parse(read(page+'/'+t.number+'.json'));
        for(let n=t.first;n<t.first+t.size;n++)emit(n,D.mesh(D.labelled(n),details));
      }
    }
  }
}
function report(){
  const rows=[...groups.values()].sort((a,b)=>sum(b.counts)-sum(a.counts)||a.k-b.k||a.spectrumText.localeCompare(b.spectrumText,'en'));
  assert.deepEqual(totals.map((_,j)=>sum(rows.map(r=>r.counts[j]))),totals);
  fs.mkdirSync(out,{recursive:true});
  const header=['degree','vertices','genus','defect_numerators_with_multiplicity','types',...totals.map((_,j)=>'family_'+(j+1)),'example','ambient_test'];
  fs.writeFileSync(path.join(out,'signatures.csv'),[header,...rows.map(x=>[x.k,x.r,x.genus,x.spectrumText,sum(x.counts),...x.counts,x.loc,x.test])].map(row=>row.join(',')).join('\n')+'\n');
  fs.writeFileSync(path.join(out,'lattice-types.csv'),[['family','atlas_link','degree','vertices','genus','defect_numerators_with_multiplicity','ambient_test'],...special].map(row=>row.join(',')).join('\n')+'\n');
  console.log('Discrete ambient monodromy:',rows.filter(x=>x.test!=='nondiscrete').length,'signatures,',special.length,'types');
  assert.deepEqual(six.map(r=>r[0]),special.filter(r=>r[2]===6).map(r=>r[1]));
  const dimensions=arr=>Array.from({length:5},(_,j)=>arr.filter(r=>r[5]===j).length);
  const sixTypes=special.filter(r=>r[2]===6);
  assert.equal(six.length,56);
  assert(six.every((r,i)=>r[5]<sixTypes[i][3]-3));
  assert.deepEqual(dimensions(six),[8,16,17,11,4]);
  assert.deepEqual(dimensions(six.filter((r,i)=>sixTypes[i][3]===12)),[1,5,1,2,4]);
  assert.equal(six.filter(r=>r[2]>0).length,16);
  assert.equal(rows.length,2014);
  assert.equal(new Set(rows.map(x=>x.genus)).size,419);
  const shared=rows.filter(x=>x.counts.filter(Boolean).length>1);
  assert.equal(shared.length,632);
  assert.equal(sum(shared.map(x=>sum(x.counts))),30317964);
  assert.equal(special.length,60);
  assert.equal(rows.filter(x=>x.test!=='nondiscrete').length,18);
  assert(!rows.some(x=>x.test==='exceptional'));
  assert.equal(sum(rows.filter(x=>60%x.k).map(x=>sum(x.counts))),400);
  assert(rows.every(x=>fs.existsSync(path.join(dist,x.loc.split('#')[0]))));
  console.log('Order-six dimensions, 0 to 4:',dimensions(six));
  fs.writeFileSync(path.join(out,'eisenstein.csv'),[['atlas_link','edges','rectangles','dimension_first_color','dimension_second_color','dimension_up_to_scale'],...six].map(r=>r.join(',')).join('\n')+'\n');
  const degrees={};
  for(const x of rows)degrees[x.k]=(degrees[x.k]||0)+sum(x.counts);
  console.log(sum(totals),'types in',rows.length,'signatures. Holonomy orders and counts:',degrees);
  console.log('Genus range',Math.min(...rows.map(x=>x.genus)),Math.max(...rows.map(x=>x.genus)));
}
dodeca();large();small();report();

