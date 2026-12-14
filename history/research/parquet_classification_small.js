// Run node research/parquet_classification_small.js from CRP.
// Read viewer indexes in their exact rank order. For each nonempty category,
// record its least local type number and reconcile every size with the audit.
'use strict';
const fs=require('node:fs'), path=require('node:path'), assert=require('node:assert/strict');
const {createHash}=require('node:crypto');
const root=path.resolve(__dirname,'..'), tmp=path.join(root,'tmp');
const dist=path.join(root,'output','dodecahedral-explorer','dist');
const text=(dir,file)=>fs.readFileSync(path.join(dir,file),'utf8');
const data=file=>JSON.parse(text(tmp,file+'.json'));
const F=data('final-families'), pass=data('final-pass'), audit=data('final-small');
const labels={6:'wheels',7:'diamonds',8:'one',9:'no-contacts',10:'paths',11:'triangles',12:'prisms',13:'cycles'};
const out={passes:{},empty:{},prisms:{},graphs:{},forms:{}};
const ids=new Set(), shapes={}, tallies={}, sub={}, branches={};
const read=(name,...files)=>new Function(files.map(f=>text(dist,f+'.js')).join('\n;\n')+'\nreturn '+name+';')();
const add=(obj,k)=>obj[k]=(obj[k]||0)+1;
const digest=keys=>createHash('sha256').update([...keys].sort().join('\n')+'\n','ascii').digest('hex');
for(const [family,label] of Object.entries(labels)){
  const ix=+family, first=out.passes[family]={}, counts={}, seen=[];
  const emit=(n,id,sector,shape,form)=>{
    assert.equal(n,seen.length+1);
    assert(!ids.has(id)&&id.match(/^[0-9a-f]{64}$/));
    ids.add(id);
    seen.push(id);
    add(counts,sector);
    first[sector]??='#type-'+n;
    if(shape){
      assert.equal(branches[shape]??=ix,ix);
      add(shapes,shape);
      out.graphs[shape]??=n;
    }
    if(form)(out.forms[family]??={})[form]??=n;
  };
  if(ix===9){
    const D=read('NoContactsData','no-contacts-data');
    const occupied={};
    for(const [i,t] of D.types.entries()){
      emit(i+1,t.id,t.pass,23);
      const key=[t.g,t.s].join(',');
      out.empty[key]??=i+1;
      add(sub,key);
      (occupied[key]??=new Set()).add(t.t);
    }
    assert.equal(Object.keys(sub).length,F.empty.length);
    for(const r of F.empty){
      const key=[r.g,r.s].join(',');
      assert.equal(sub[key],r.types);
      assert.equal(occupied[key].size,r.templates);
      assert.equal(D.branches[r.g],r.branch);
      assert.equal(D.parts[r.s],r.part);
    }
  }else if(ix===12){
    const D=read('PrismData','prisms-data');
    for(const [i,t] of D.types.entries()){
      emit(i+1,t.id,t.seed);
      const key=[t.seed,t.kind].join(',');
      out.prisms[key]??=i+1;
      add(tallies,key);
    }
    for(const r of F.prisms)r.rows.forEach((n,j)=>assert.equal(tallies[[r.seed,j].join(',')]||0,n));
    assert.equal(F.prisms.reduce((s,r)=>s+r.rows.filter(Boolean).length,0),Object.keys(tallies).length);
  }else if(ix===13){
    const D=read('CycleData','cycles-data');
    assert.equal(D.templates.length,F.cycles.length);
    for(const [i,t] of D.types.entries()){
      assert.equal(t.n,i+1);
      const r=F.cycles[t.template-1];
      assert(t.n>=r.first&&t.n<r.first+r.types&&t.shape===r.shape);
      emit(t.n,t.id,t.sector,t.shape,t.template);
    }
    for(const r of F.cycles){
      const t=D.templates[r.n-1];
      assert.equal(t.number,r.n);
      assert.equal(t.count,r.types);
      assert.equal(t.first,r.first);
      assert.equal(t.first,out.forms[family][r.n]);
    }
  }else{
    const file=ix===6?'wheel':ix===7?'diamond':label;
    const D=read('Wheels',file+'-data','wheel-index');
    assert.equal(D.templates.length,F[label].length);
    for(const t of D.templates){
      const r=F[label][t.number-1], shape=t.shape??(ix===7?3:t.edges.length===10?1:2);
      assert.deepEqual([t.number,t.size,t.first,t.template_id??t.id,shape],[r.n,r.types,r.first,r.template,r.shape]);
      const details=JSON.parse(text(dist,label+'/'+t.number+'.json'));
      assert.equal(details.length,t.cores.length);
      assert.equal(t.cores.length,r.cores.length);
      for(const c of t.cores){
        const ref=r.cores[c.index],g=details[c.index];
        assert.deepEqual([c.first,c.masks.length,g.id],[ref.first,ref.types,ref.uid]);
        assert.equal(g.info.length,c.masks.length);
        for(const [k,[id,sector]] of g.info.entries()){
          const n=c.first+k,state=D.labelled(n);
          assert(state.t===t&&state.c===c&&state.idx===k&&state.n===n);
          emit(n,id,sector,shape,t.number);
        }
      }
      assert.equal(out.forms[family][t.number],r.first);
    }
    assert.equal(D.types.length,seen.length+1);
  }
  assert.equal(seen.length,pass.row_totals[ix-1]);
  assert.deepEqual(pass.passes.map(k=>counts[k]||0),pass.rows[ix-1]);
  assert.deepEqual(counts,audit.families[label].passes);
  assert.equal(digest(seen),audit.families[label].sorted_id_lines_sha256);
  console.log(label,seen.length,'types,',Object.keys(first).length,'passes,',Object.keys(out.forms[family]||{}).length,'forms');
}
assert.deepEqual(shapes,audit.shapes);
assert.equal(ids.size,56142);
assert.equal(digest(ids),audit.sorted_id_lines_sha256);
assert.equal(Object.keys(out.graphs).length,23);
fs.writeFileSync(path.join(tmp,'classification-small.json'),JSON.stringify(out,null,2)+'\n');
