// Extract the native parameter cells in the shipped Atlas, including the two
// places where type numbers are local to a cell. Run from any directory.
const path=require('node:path'), assert=require('node:assert/strict');
process.chdir(path.join(__dirname,'../output/dodecahedral-explorer/dist'));
const fs=require('fs');let read=f=>fs.readFileSync(f+'.js','utf8');let run=(fs,o)=>Function(fs.map(read).join('\n')+'\nreturn '+o)();let a=run(['host','atlas-data','atlas'],'atlas'),r=run(['rot-data','rot-index'],'RotIndex'),b=run(['ico-data','bi-data','bi-index'],'BiIndex'),br=run(['rot-data','rot-index','br-data','br-index'],'BrIndex'),i=run(['ico-data','ico-patterns'],'IcoPatterns'),d=run(['no-contacts-data'],'NoContactsData');

const sum=x=>x.reduce((s,v)=>s+v,0),poles=c=>c.R.filter(v=>v>=30).length;
const out={};
out.dodeca=Object.entries(a).map(([key,groups])=>{
 const [m,u]=key.split(',').map(Number);
 return {m,u,placements:groups.length,types:sum(groups.map(g=>sum(g.counts)))};
});
out.joins=r.joins.map(j=>{
 const rows=[0,1,2].map(p=>sum(j.cores.filter(c=>poles(c)==p).map(c=>c.total)));
 assert.equal(sum(rows),j.total);
 return {kind:j.kind,word:j.word,cores:j.cores.length,rows,types:j.total,
         full:sum(j.cores.filter(c=>!c.R.length).map(c=>c.total))};
});
out.midpoint=i.cores.map((c,j)=>({n:j+1,k:c.cut.length,cut:c.cut,rule:c.rule,types:c.types,first:c.first}));
out.br=br.cores.map(c=>({b:c.b,p:c.p,join:c.join,types:c.total,uid:c.uid,first:c.start}));
out.bi=b.cores.map(c=>({b:c.bevels.length,k:c.cut.length,types:c.types,uid:c.core,first:c.first}));
for(let [base,slug] of [['wheel','wheels'],['diamond','diamonds'],['one','one'],['paths','paths'],['triangles','triangles']]){
 const x=run([base+'-data','wheel-index'],'Wheels');
 out[slug]=x.templates.map(t=>{
 const data=JSON.parse(fs.readFileSync(slug+'/'+t.number+'.json','utf8'));
 const coreRows=t.cores.map(c=>({uid:data[c.index].id,first:c.first,types:c.masks.length}));
 assert.equal(sum(coreRows.map(c=>c.types)),t.size);
 return {n:t.number,shape:t.shape??(base==='diamond'?3:t.edges.length===10?1:2),
  word:t.word,template:t.template_id??t.id,cores:coreRows,first:t.first,types:t.size};
 });
}
out.empty=[];
for (const [g,branch] of d.branches.entries())for (const [s,part] of d.parts.entries()){
 const types=d.types.filter(t=>t.g===g&&t.s===s);
 if(types.length) out.empty.push({g,s,branch,part,types:types.length,templates:new Set(types.map(t=>t.t)).size});
}
const P=run(['prisms-data'],'PrismData'),C=run(['cycles-data'],'CycleData');
out.prisms=[...new Set(P.types.map(t=>t.seed))].map(seed=>({seed,rows:[0,1,2].map(k=>P.types.filter(t=>t.seed===seed&&t.kind===k).length)}));
out.cycles=C.templates.map(t=>{
 const types=C.types.filter(c=>c.template===t.number);
 assert.equal(types.length,t.count);
 assert.deepEqual(types.map(c=>c.n),Array.from({length:t.count},(_,i)=>i+t.first));
 return {n:t.number,shape:t.shape,types:t.count,first:t.first,words:sum(types.map(c=>c.equivalent.length)),
         representatives:types.map(c=>c.pattern)};
});
const dest=path.join(__dirname,'../tmp/final-families.json');
fs.writeFileSync(dest,JSON.stringify(out,null,1)+'\n');
console.log('Saved',dest);

