(() => {
  'use strict';
  const { $,icon,num,sum,announce,plur,setNumber,field,modal }=AtlasUI;
  const { joins,masks,popcount,valid,rank }=RotIndex;
  const F=FaceFilter, {total}=BrIndex;
  const cells=BrIndex.cells.map(c=>({...c}));
  const { node,pair,edge,miniature }=BrMap;
  const { tipText,before,filterCell,span,showWorkspace,strip,renderOpenings,groupedChoices,
          closeOpening,edit,completion,changesFrom }=RotControls(BrMap,choose);
  const bars=c=>c.bevels.map(edge).join(' · ');
  const optionTotal=pool=>sum(pool.map(c=>c.match.size));
  const types=n=>num(n)+(n===1?' type':' types');
  let state,recipe,mesh,focusIndex=0;

  for (let b=1;b<=3;b++) {
    const tr=$('matrix').insertRow();
    const bars=Array.from({length:b},(_,i)=>'<rect x="'+(2+10*i)+'" y="2" width="7" height="16" rx="1"/>');
    tr.innerHTML='<th scope="row"><span>'+b+'<svg width="34" height="20" viewBox="0 0 34 20" aria-hidden="true">'+
      '<g transform="translate(4 0) skewX(-13)" fill="#f3999a" stroke="#a44a5c">'+bars.join('')+'</g></svg></span></th>';
    for (const cell of cells.filter(c=>c.b===b)) {
      const td=tr.insertCell();
      if (!cell.total) {
        td.textContent='—';
        td.title='Three disjoint bevels need six tips. Only five lateral positions can be restored.';
        td.setAttribute('aria-label',td.title);
        continue;
      }
      const button=document.createElement('button');
      filterCell(cell);
      button.disabled=!cell.matchCount;
      button.textContent=cell.matchCount?num(cell.matchCount):'—';
      button.dataset.cell=cell.id;
      button.title=[plur(b,'bevel'),plur(cell.p,'restored pole'),plur(cell.list.length,'core'),types(cell.matchCount)].join(', ');
      button.setAttribute('aria-label',button.title);
      button.onclick=()=>{
        if (state.cell!==cell) changeCore(closest(cell.list));
        showWorkspace();
      };
      td.append(button);
    }
  }
  // Retain as much of the previous construction as the new choice permits.
  function closest(pool) {
    const {core}=state;
    const score=c=>(c.join!==core.join?100:0)+
      8*(c.R.length+core.R.length-2*c.R.filter(i=>core.R.includes(i)).length)+
      popcount(c.matchMask^core.matchMask);
    return pool.reduce((a,b)=>score(a)<=score(b)?a:b);
  }
  function go(n,display) {
    const {core}=BrIndex.type(n);
    choose(cells[core.cell],n,display);
  }
  function choose(cell,n,display) {
    if (!F.allow(n)) return;
    const {core,mask}=BrIndex.type(n);
    const i=n-core.start, k=popcount(mask), p=i-before(core,k);
    const shown=display!=null && rank(core,display)===i ? display : mask;
    const reframe=state?.core.matchMask!==core.matchMask;
    mesh=BrGeometry.build(core,shown);
    state={cell,n,core,k,p,mask:shown};
    recipe={contactMap:BrMap,mask:shown,core,draft:null,toggleTip,toggleBevel,closeOpening};
    $('status').hidden=true;
    const hash='#type-'+n+(shown!==mask?'-'+shown.toString(16):'');
    if (location.hash!==hash) history.replaceState(null,'',hash);
    for (const btn of document.querySelectorAll('[data-cell]')) btn.setAttribute('aria-pressed',+btn.dataset.cell===cell.id);
    document.querySelectorAll('#families thead th').forEach((th,i)=>th.classList.toggle('active',i===cell.p+1));
    document.querySelectorAll('#matrix th').forEach((th,i)=>th.classList.toggle('active',i===cell.row));
    const v=mesh.vertices.length, f=mesh.faces.length;
    $('stats').innerHTML=[[v,'vertices'],[v+f-2,'edges'],[f,'faces']].map(([q,l])=>'<span><strong>'+q+'</strong> '+l+'</span>').join('');
    $('solid').setAttribute('aria-label','Beveled paired rotundas, '+plur(core.b,'bevel')+', '+plur(k,'opening')+', type '+num(n));
    renderChoices();
    $('prev').disabled=n===1;
    $('next').disabled=n===total;
    $('type-input').innerHTML='<label class="count-input">Type <input aria-label="Beveled rotunda type number"> of '+num(total)+'</label>';
    setNumber($('type-input').querySelector('input'),n,total,go);
    View.show(recipe,mesh,edit);
    if (reframe) {
      View.reset();
      focusIndex=0;
    }
    const focus=$('focusBevel');
    const next=()=>{focus.title='Face bevel '+edge(core.bevels[focusIndex]);};
    next();
    focus.onclick=()=>{
      const site=core.bevels[focusIndex];
      View.focusBevel(site);
      focusIndex=(focusIndex+1)%core.b;
      next();
    };
    F.pager();
  }

  function changeCore(core) {
    if (core===state.core) return;
    const previous=state, target=state.mask&core.available;
    const mask=valid(core,target)?target:completion(core,target,target);
    const n=core.start+rank(core,mask);
    if (!F.ok(n)) {
      go(core.match.first);
      return announce('Showing the first matching opening pattern for this core.',()=>go(previous.n,previous.mask));
    }
    go(n,mask);
    if (mask!==previous.mask) announce('Adjusted contacts to fit this core.',()=>go(previous.n,previous.mask));
  }
  function toggleTip(i) {
    const {core}=state;
    const tips=core.R.includes(i)?core.R.filter(v=>v!==i):core.R.concat(i);
    updateMap(tips,core.matchMask,(core.R.includes(i)?'Restored pentagon ':'Restored tip ')+node(i));
  }
  function toggleBevel(site) {
    const {core}=state;
    const remove=core.bevels.includes(site);
    if (remove && core.b===1) return lastBevel();
    const overlap=core.bevels.filter(i=>pair(i).some(v=>pair(site).includes(v)));
    let next=remove?0:1<<site;
    for (const i of core.bevels) if (!overlap.includes(i)) next|=1<<i;
    const action=remove?'Removed ':overlap.length?'Replaced '+overlap.map(edge).join(' and ')+' with ':'Added ';
    updateMap(core.R,next,action+edge(site));
  }
  function updateMap(tips,match,message) {
    const previous=state;
    const {core,mask,permutation:g}=BrIndex.locate(state.core.join,tips,match,state.mask);
    const result=valid(core,mask)?mask:completion(core,mask,mask);
    const n=core.start+rank(core,result);
    if (!F.allow(n)) return;
    const relabel=g.some((v,i)=>v!==i);
    const originalLabels=RotIndex.move(result,g.map((_,i)=>g.indexOf(i)));
    const changes=changesFrom({sites:Array.from({length:20},(_,i)=>i)},state.mask,originalLabels);
    function commit() {
      go(n,result);
      announce(message+(relabel?' · Wheels relabelled':''),()=>go(previous.n,previous.mask));
    }
    if (!changes.length) return commit();
    modal('Adjust contacts?', '<p>This change needs a different opening pattern. The closest choice makes these edits on the current map.</p>'+
      changes.map(x=>'<div class="extra-change">'+x+'</div>').join('')+
      '<div class="close-actions"><button id="cancelChange" class="bordered">Cancel</button><button id="applyClosure">Apply changes</button></div>');
    $('cancelChange').onclick=()=>$('dialog').close();
    $('applyClosure').onclick=()=>{$('dialog').close();commit();};
  }
  function renderChoices() {
    const {core}=state, join=joins[core.join];
    $('selectors').replaceChildren();
    function pick(label,id,html,value,action) {
      const wrap=field('',label);
      wrap.innerHTML='<button class="pick" id="'+id+'" aria-haspopup="dialog" aria-label="Choose '+label.toLowerCase()+', current '+value+'">'+html+icon('down')+'</button>';
      $(id).onclick=action;
    }
    pick('Seam pattern','seamPick',strip(join)+'<span>'+plur(join.shifts.length,'shift')+'</span>',join.word,seamChoices);
    pick('Restored tips','tipPick','<span>'+tipText(core)+'</span>',tipText(core),tipChoices);
    pick('Bevel placement','bevelPick','<span class="bar-list">'+core.bevels.map(i=>'<b>'+edge(i)+'</b>').join('')+'</span>',bars(core),bevelChoices);
    renderOpenings(state,recipe);
    const summary=document.createElement('div');
    summary.className='rule-row';
    summary.innerHTML='<button class="plain" id="rules" aria-haspopup="dialog">'+icon('book')+'Opening rules</button>'+
      '<span>Core '+num(core.number)+' · '+types(core.match.size)+'</span>';
    $('selectors').append(summary);
    $('rules').onclick=openingRules;
  }
  function seamChoices() {
    const {cell,core}=state, groups=new Map();
    const options=joins.filter(j=>cell.list.some(c=>c.join===j.id));
    for (const join of options) {
      const pool=cell.list.filter(c=>c.join===join.id);
      const title=plur(join.shifts.length,'shift');
      if (!groups.has(title)) groups.set(title,[]);
      groups.get(title).push({
        html:strip(join)+'<small>'+types(optionTotal(pool))+'</small>',
        active:join.id===core.join,action:()=>changeCore(closest(pool))
      });
    }
    groupedChoices(plur(options.length,'seam pattern'),'Read positions 0 to 4 from left to right. A dot keeps a common edge. A blue + shifts toward the upper cap, a green − toward the lower. Counts include all tips, bevels and openings for '+plur(cell.b,'bevel')+' and '+plur(cell.p,'restored pole')+'.',groups);
  }
  function tipChoices() {
    const {cell,core}=state, groups=new Map();
    const pool=cell.list.filter(c=>c.join===core.join);
    for (const parent of new Set(pool.map(c=>c.parent))) {
      const c=RotIndex.cores[parent], options=pool.filter(x=>x.parent===parent);
      const label=plur(c.R.length-cell.p,'lateral tip');
      if (!groups.has(label)) groups.set(label,[]);
      groups.get(label).push({
        html:miniature(c,0,true)+'<strong>'+tipText(c)+'</strong><small>'+types(optionTotal(options))+'</small>',
        active:parent===core.parent,action:()=>changeCore(closest(options))
      });
    }
    groupedChoices('Restored tips','Pink dots are tips. Dashes mark edges available for beveling. U and L are the poles. Read 0 to 4 clockwise from the top of each wheel. Each choice allows '+plur(cell.b,'bevel')+'.',new Map([...groups].sort(([a],[b])=>parseInt(a)-parseInt(b))));
  }
  function bevelChoices() {
    const {core,cell}=state;
    const options=cell.list.filter(c=>c.parent===core.parent);
    const items=options.map(c=>({
      html:miniature(c,0,true)+'<strong>'+bars(c)+'</strong><small>'+types(c.match.size)+'</small>',
      active:c===core,action:()=>changeCore(c)
    }));
    groupedChoices('Bevel placement','Each coral bar joins two tips that share an edge. No two bars can touch. Dashes show other possible edges. Equivalent placements appear once, including reflections.',
      [[plur(options.length,'placement')+' with '+plur(core.b,'bevel'),items]]);
    $('content').insertAdjacentHTML('beforeend',parentLink());
  }
  function parentLink() {
    const {core,mask}=state;
    const parent=RotIndex.cores[core.parent];
    const target=valid(parent,mask)?mask:completion(parent,mask,mask);
    if (F.active && (!F.totals[2] || !F.acceptsMesh(RotGeometry.build(parent,target)))) {
      return '<div class="parent-link"><p>The parent without bevels is excluded by the face filter.</p></div>';
    }
    const offset=sum(RotIndex.cores.slice(0,parent.id).filter(c=>c.kind==='seam' &&
      c.R.filter(i=>i>=30).length===core.p).map(c=>c.total));
    const n=1+offset+rank(parent,target);
    const href=F.url('rotundas.html#seam-'+core.p+'-'+n+'-'+target.toString(16));
    const diff=changesFrom(parent,mask,target);
    const hint=diff.length?'The parent needs a different opening pattern. '+diff.join('. ')+'.':'The parent keeps the same opening pattern.';
    return '<div class="parent-link"><a href="'+href+'">View paired rotunda without bevels '+icon('right')+'</a><p>'+hint+'</p></div>';
  }
  function lastBevel() {
    modal('Remove the last bevel?', '<p>Without the rectangle at '+bars(state.core)+', this construction belongs to Paired rotundas.</p>'+
      parentLink()+'<button class="bordered" id="keepBevel">Keep this bevel</button>');
    $('keepBevel').onclick=()=>$('dialog').close();
  }
  function openingRules() {
    const {core,mask}=state;
    const min=core.counts.findIndex(n=>n>0);
    const visibleMin=core.counts.findIndex((n,k)=>n && span(core,k).size);
    function side(m) {
      const items=core.sites.filter(i=>m&(1<<i)).map(i=>
        '<span class="contact'+(mask&(1<<i)?' open':'')+'">'+edge(i)+'</span>');
      return items.join(' ')||'<em>Always empty</em>';
    }
    const required=core.pairs.filter(p=>p.includes(-1));
    const linked=core.pairs.filter(p=>!p.includes(-1));
    let rules=core.pairs.length?'<p>These conditions let all the faces close. Orange marks your open contacts. U is the left wheel and L the right.</p>':
      '<p>Every subset of the '+plur(core.sites.length,'available contact')+' is allowed. Each contact can be opened or closed independently.</p>';
    if (required.length) rules+='<p>Open at least one contact in each row.</p>'+
      '<div class="rule-list required">'+required.map(([a,b])=>'<div><div>'+side(a===-1?b:a)+'</div></div>').join('')+'</div>';
    if (linked.length) rules+='<p>In each pair below, open at least one contact on each side or leave both sides closed.</p>'+
      '<div class="rule-list">'+linked.map(([a,b])=>'<div><div>'+side(a)+'</div><span>⇔</span><div>'+side(b)+'</div></div>').join('')+'</div>';
    modal('Opening rules','<div class="rule-figure">'+miniature(core,mask,true)+'</div>'+
      '<h3>Minimum of '+plur(min,'open contact')+'</h3>'+
      (visibleMin>min?'<p>With the current face filter, the smallest matching pattern has '+plur(visibleMin,'open contact')+'.</p>':'')+rules+
      '<h3>'+types(core.match.size)+' for this core'+(F.active?' with the current filter':'')+'</h3><p>'+
      (core.symmetry===1?'Only the identity preserves this core. Each valid pattern has its own number.':
       'The core has '+core.symmetry+' symmetries. Patterns related by one of them share a number.')+'</p>');
  }

  $('prev').onclick=()=>go(state.n-1);
  $('next').onclick=()=>go(state.n+1);
  $('random').onclick=()=>{
    const n=1+Math.floor(Math.random()*(total-1));
    go(n>=state.n?n+1:n);
  };
  function typeData() {
    const {cell,n,core,k,p,mask}=state;
    const patterns=span(core,k);
    const opened=core.sites.filter(i=>mask&(1<<i));
    const describe = items=>items.join(', ')||'None';
    function table(title,header,rows) {
      return '<details><summary>'+title+' ('+rows.length+')</summary><table><thead><tr>'+
        header.map(x=>'<th>'+x+'</th>').join('')+'</tr></thead><tbody>'+
        rows.map((a,j)=>'<tr><td>'+j+'</td>'+a.map(x=>'<td>'+x+'</td>').join('')+'</tr>').join('')+'</tbody></table></details>';
    }
    const shifts=joins[core.join].shifts.map(node);
    const values=[
      ['Core',num(core.number)+' of '+num(BrIndex.cores.length)],['Seam',strip(joins[core.join])],['Shifted positions',describe(shifts)],
      ['Restored tips',tipText(core)],['Bevels',bars(core)],
      ['Open contacts',k+' of '+core.sites.length],['Upper',describe(opened.filter(i=>i<10).map(edge))],
      ['Lower',describe(opened.filter(i=>i>=10).map(edge))],[F.active?'Matching pattern':'Pattern',num(patterns.index(n)+1)+' of '+num(patterns.size)],
      ['Core symmetries',core.symmetry],[F.active?'Matches for this core':'Types for this core',num(core.match.size)]
    ];
    modal('Type '+num(n)+' of '+num(total),
      '<dl class="properties">'+values.map(([key,val])=>'<dt>'+key+'</dt><dd>'+val+'</dd>').join('')+'</dl>'+parentLink()+
      '<h3>Displayed realization</h3><p>The model shows one convex realization. Edge lengths vary to close every face with the specified angles. Coordinates are numerical, centered at the mean of the vertices. Facet cycles run in outward order.</p>'+
      table('Vertex coordinates',['ID','x','y','z'],mesh.vertices.map(pt=>pt.map(x=>Number(x.toFixed(6)))))+
      table('Facet cycles',['ID','Vertices','Angle labels'],mesh.faces.map(f=>[f.v.join(' '),f.angles.join(' ')]))+
      '<p class="footnote">Angle label <i>k</i> means 180° − 360°/<i>k</i>.</p>'+
      '<button id="download" class="bordered">'+icon('download')+'Download JSON</button>');
    $('download').onclick=()=>{
      const record={family:'Beveled paired rotundas',familyNumber:n,join:core.kind,restoredPoles:cell.p,
        bevelCount:core.b,bevels:core.bevels.map(edge),bevelSites:core.bevels,coreId:core.uid,coreNumber:core.number,
        coreSymmetries:core.symmetry,openingRules:core.pairs,
        ruleConvention:'Both masks in each pair must intersect the opening mask or both miss. -1 always intersects.',
        wheelContacts:Array.from({length:20},(_,i)=>edge(i)),
        seam:core.word||null,shiftedPositions:shifts,restoredTips:core.R.map(node),ordinaryShifts:core.S.map(node),
        openingCount:k,pattern:p+1,availableContacts:core.sites.map(edge),openingMask:mask,canonicalMask:RotIndex.canonical(core,mask),
        openContacts:opened.map(edge),nodeNames:Object.fromEntries(Array.from({length:12},(_,i)=>[20+i,node(20+i)])),
        angleConvention:'180 - 360/k degrees',...mesh};
      const a=document.createElement('a');
      a.href=URL.createObjectURL(new Blob([JSON.stringify(record,null,2)],{type:'application/json'}));
      a.download='beveled-rotundas-'+n+'.json';
      a.click();
      setTimeout(()=>URL.revokeObjectURL(a.href),2000);
    };
  }
  $('details').onclick=typeData;
  window.addEventListener('resize',()=>{if ($('workspace').classList.contains('map-mode')) View.drawMap();});
  AtlasUI.bindNavigation(()=>go(1),hash=>{
    const link=/^#type-(\d+)(?:-([0-9a-f]{1,5}))?$/i.exec(hash);
    if (!link || !BrIndex.type(+link[1])) return false;
    go(+link[1],parseInt(link[2],16));
    return true;
  });
})();
