// Each construction table uses disjoint runs of the original family order.
// A run records the count and first occurrence of every distinct face set.
// This page never has to download any individual viewer's ordinal stream.
(() => {
  'use strict';
  const F=FaceFilter;
  const $=selector=>document.querySelector(selector);
  const infinite=$('#infinite-index');
  for(const a of infinite.querySelectorAll('a')){
    const kind=a.dataset.kind;
    const sizes=F.infinite?.filter(m=>m.kind===kind).map(m=>m.n);
    if(sizes){
      if(!sizes.length){a.remove();continue;}
      a.href=F.url('infinite.html'+InfiniteFamilies.hash(kind,sizes[0]));
      a.querySelector('span').insertAdjacentHTML('beforeend','<small><i>n</i> = '+sizes.join(', ')+'</small>');
    }
    a.insertAdjacentHTML('afterbegin',InfiniteUI.preview(kind,sizes?.[0]));
  }
  if(!F.active)return;
  infinite.hidden=!F.infinite.length;
  $('.infinite-heading p').textContent=F.infinite.length+(F.infinite.length===1?' matching type':' matching types');
  const {families,labels,names}=FaceIndex;
  const fmt=n=>n.toLocaleString('en-US');
  const fam=[...document.querySelectorAll('#byFamily .entry')];
  const passes=[...document.querySelectorAll('#byPass .entry')];
  const pages=fam.map(el=>el.querySelector('summary a').href.split(/[?#]/)[0]);
  function empty(){return {n:0,f:Infinity,first:Infinity,cores:0,forms:0,templates:new Set(),original:0};}
  function add(a,b){
    a.original+=b.original;
    if(!b.n)return a;
    if(b.f<a.f||b.f===a.f&&b.first<a.first){a.f=b.f;a.first=b.first;}
    a.n+=b.n;a.cores+=b.cores;a.forms+=b.forms;
    for(const t of b.templates)a.templates.add(t);
    return a;
  }
  const sum=arr=>arr.reduce(add,empty());
  const cross=fam.map(()=>passes.map(empty));
  const atoms=FaceBlocks.atoms.map(([f,terms,cores,template],id)=>{
    const a=empty(), masks=families[f].masks;
    for(const [i,n,first] of terms){
      const mask=masks[i],p=31-Math.clz32(mask&-mask);
      const part={...empty(),f,first,n:F.accepts(mask)?n:0,original:n};
      add(a,part);add(cross[f-1][p],part);
    }
    if(a.n){
      a.forms=1;
      if(template || f===13)a.templates.add(template||id);
      for(const [mult,...indices] of cores)if(indices.some(i=>F.accepts(masks[i])))a.cores+=mult;
    }
    return a;
  });
  const byPass=passes.map((_,j)=>cross.map(row=>row[j]));
  const url=a=>F.url(pages[a.f-1]+F.hash(a.f,a.first));
  function link(cell,a,value,what){
    if(!a.n){
      cell.innerHTML='<span class="absent">–</span>';
      return;
    }
    const anchor=cell.querySelector('a');
    if(!anchor)return;
    anchor.href=url(a);
    anchor.title='Open the first matching type in '+names[a.f-1];
    if(value!==undefined)anchor.textContent=fmt(value);
    if(anchor.hasAttribute('aria-label'))anchor.setAttribute('aria-label',what+', '+fmt(a.n)+' matching types. '+anchor.title);
  }
  const matrix={joins:2,seams:2,midpoint:2,br:1,bi:1,prisms:1,summary:1};
  const metadata={Placements:'cores',Cores:'cores',Forms:'forms',Variants:'forms',Patterns:'forms',Templates:'templates'};
  const title={
    seams:'Partial seams',patterns:'Cut patterns','br-cores':'Core counts by cell','bi-cores':'Core counts by cell',
    variants:'Construction variants',cycle_forms:'Templates'
  };
  function records(key){
    if(key==='summary')return cross.map(row=>[sum(row.slice(0,16)),row[16],sum(row.slice(17))]);
    if(key.startsWith('family-'))return cross[+key.slice(7)-1].filter(a=>a.original).map(a=>[a]);
    if(key.startsWith('pass-'))return byPass[labels.indexOf(key.slice(5))].filter(a=>a.original).map(a=>[a]);
    return FaceBlocks.tables[key].map(row=>(matrix[key]?row:[row]).map(ids=>sum(ids.map(i=>atoms[i]))));
  }
  for(const table of document.querySelectorAll('table[data-table]')){
    const key=table.dataset.table,rows=records(key),offset=matrix[key];
    const headers=[...table.tHead.rows[0].cells].map(c=>c.textContent);
    const render=(tr,arr)=>{
      const all=sum(arr);
      tr.classList.toggle('ff-zero',!all.n);
      const what=tr.cells[0].textContent;
      for(const [i,cell] of [...tr.cells].entries()){
        let a=all,v;
        if(i===tr.cells.length-1)v=a.n;
        else if(offset && i>=offset){a=arr[i-offset];v=a.n;}
        else if(headers[i] in metadata){
          v=headers[i]==='Templates'?a.templates.size:a[metadata[headers[i]]];
          if(!v && !cell.querySelector('a'))continue;
        }
        link(cell,a,v,what+(i?' · '+headers[i]:''));
      }
      return all.n>0;
    };
    let n=0;
    rows.forEach((row,i)=>{if(render(table.tBodies[0].rows[i],row))n++;});
    render(table.tFoot.rows[0],rows[0].map((_,i)=>sum(rows.map(row=>row[i]))));
    const more=table.closest('.more');
    if(more){
      more.classList.toggle('ff-zero',!n);
      if(key!=='summary')more.querySelector('summary').textContent=
        (title[key]||(key.startsWith('family-')?'Original census passes':'Forms in Atlas order'))+' · '+n;
      else more.querySelector('summary').textContent='Compare families before, in and after pass B';
    }
  }
  function register(panel,list,counts,singular,plural){
    let n=0;
    list.forEach((el,i)=>{
      const a=sum(counts[i]);
      if(a.n)n++;
      el.classList.toggle('ff-zero',!a.n);
      link(el.querySelector('summary strong'),a,a.n,el.querySelector('.name').textContent);
    });
    const label=n+' '+(n===1?singular:plural);
    $(panel+' .grand strong').textContent=fmt(F.total);
    $(panel+' .grand .split').textContent=label;
    $('[aria-controls="'+panel.slice(1)+'"]').textContent=label;
  }
  register('#byFamily',fam,cross,'family','families');
  register('#byPass',passes,byPass,'face pass','face passes');
  const notes={
    3:'Each selected vertex becomes a pentagon. The three rule columns distinguish free openings, balanced openings and directed cycles.',
    8:'Each form records the contact graph of the pentagons. Restoring tips gives a core. Opening the allowed contacts gives a type. Several forms may share a census template.',
    9:'Every type has its own core. A census template can occur in more than one construction.',
    13:'Each graph describes a completed template. The allowed rectangle patterns distinguish types up to symmetry.'
  };
  notes[10]=notes[8];
  for(const [k,text] of Object.entries(notes))fam[k-1].querySelector('.inside p').textContent=text;
  $('h1').textContent='Filtered classification';
  $('.stat strong').textContent=fmt(F.overall);
  $('.stat small').textContent=fmt(F.total)+' in the finite census · '+F.infinite.length+' in Infinite';
  $('header p').textContent=F.overall?'Only types meeting every face condition are shown. Family, form and type numbers keep their original meaning.':
    'No Atlas types meet all these conditions. Remove a condition below or choose Faces to revise your selection.';
  $('.end h2').textContent='Checks on the full finite census';
  const viewer=$('#viewer');
  const first=sum(cross.flat());
  const firstInfinite=infinite.querySelector('a');
  function restoreViewer(){
    const u=new URL(viewer.href),normal=s=>s.replace(/(index)?\.html$/,'').replace(/\/$/,'');
    const i=pages.findIndex(p=>normal(new URL(p).pathname)===normal(u.pathname));
    if(!F.overall){
      viewer.hidden=true;
      $('.mast .brand').href=F.url('classification.html');
      return;
    }
    const fallback=first.n?url(first):firstInfinite.href;
    $('.mast .brand').href=fallback;
    if(firstInfinite && normal(u.pathname)===normal(firstInfinite.pathname)){
      const match=F.infinite.some(m=>InfiniteFamilies.hash(m.kind,m.n)===u.hash);
      const sameKind=[...infinite.querySelectorAll('a')].find(a=>u.hash.startsWith('#'+a.dataset.kind+'-'));
      viewer.href=match?F.url(u.href):(sameKind||firstInfinite).href;
    }else viewer.href=i>=0 && F.totals[i+1]?F.url(u.href):fallback;
  }
  restoreViewer();
  window.addEventListener('pageshow',restoreViewer);
  if(!F.total){
    $('.controls').hidden=true;
    panels.forEach(p=>p.hidden=true);
  }
  sync();
})();
