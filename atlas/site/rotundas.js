(() => {
  'use strict';
  const { $, icon, num, sum, announce, plur, setNumber, field, modal } = AtlasUI;
  const { joins, cores, masks, popcount, valid, rank } = RotIndex;
  const { node, edge } = RotMap;
  const F=FaceFilter;
  const kinds = ['seam','rectangles0','rectangles1','trapezoids1','antiprism'];
  const names = ['Partial seam','Aligned','Staggered','Trapezoids','Antiprism'];
  const belt = ['Partial seam','Aligned rectangles','Staggered rectangles','Alternating trapezoids','Decagonal antiprism'];
  const explanations = [
    'The five positions may stay joined or shift toward either cap.',
    'Ten rectangles connect matching pentagons across the belt.',
    'Ten rectangles connect rims offset by one rim edge.',
    'Ten trapezoids alternate direction around the belt.',
    'Twenty triangles join the rims in an antiprism band.'
  ];
  const poles = c => c.R.filter(i=>i>=30).length;
  const {tipText,before,filterCell,span,showWorkspace,strip,renderOpenings,groupedChoices,closeOpening,edit,completion}=RotControls(RotMap,choose);
  const cells = [];
  let total=0;
  // Number the 15 cells in reading order. Each core occupies a single interval.
  for (const [row, kind] of kinds.entries()) {
    const tr=$('matrix').insertRow();
    tr.innerHTML='<th scope="row" title="'+explanations[row]+'"><span>'+diagram(row)+names[row]+'</span></th>';
    for (let p=0;p<=2;p++) {
      const list=cores.filter(c=>c.kind===kind && poles(c)===p);
      const cell={id:3*row+p,row,kind,p,list,base:total,total:0};
      for (const c of list) {
        c.start=cell.total+1;
        c.cell=cell.id;
        cell.total+=c.total;
      }
      total+=cell.total;
      cells.push(cell);
      const button=document.createElement('button');
      filterCell(cell,cell.base);
      button.disabled=!cell.matchCount;
      button.textContent=cell.matchCount?num(cell.matchCount):'—';
      button.dataset.cell=cell.id;
      button.setAttribute('aria-label',belt[row]+', '+plur(p,'restored pole')+', '+num(cell.matchCount)+(cell.matchCount===1?' type':' types'));
      button.title=button.getAttribute('aria-label');
      button.onclick=()=>{
        if (state.cell!==cell) choose(cell,cell.list[0].match.first);
        showWorkspace();
      };
      tr.insertCell().append(button);
    }
  }
  function diagram(row) {
    const t = [
      'M1 10h9l3-4h7l3 4h8M10 10h13',
      'M1 6h30v8H1zM8 6v8m8-8v8m8-8v8M1 3h7m8 0h8M1 17h7m8 0h8',
      'M1 6h30v8H1zM8 6v8m8-8v8m8-8v8M1 3h7m8 0h8M8 17h8m8 0h7',
      'M1 6h30v8H1zM6 6l4 8m8-8-4 8m9-8 4 8',
      'M1 6h30v8H1zM1 14l5-8 5 8 5-8 5 8 5-8 5 8'
    ][row];
    return '<svg aria-hidden="true" viewBox="0 0 32 20" width="29" height="19" fill="none" stroke="currentColor" stroke-width="1.4" stroke-linejoin="round"><path d="'+t+'"/></svg>';
  }
  let state, mesh, recipe;
  function choose(cell,n,display) {
    if (!F.allow(cell.base+n)) return;
    const core=cell.list.findLast(c=>c.start<=n);
    const i=n-core.start, mask=masks(core)[i], k=popcount(mask), p=i-before(core,k);
    const shown=display!=null && rank(core,display)===i ? display : mask;
    const nextMesh=RotGeometry.build(core,shown);
    mesh=nextMesh;
    const reframe=state?.cell.row!==cell.row;
    state={cell,n,core,k,p,mask:shown};
    recipe={contactMap:RotMap,mask:shown,core,draft:null,toggleTip,closeOpening};
    if ($('status').querySelector('button')) $('status').hidden=true;
    const hash='#'+[cell.kind,cell.p,n].join('-')+(shown!==mask?'-'+shown.toString(16):'');
    if (location.hash!==hash) history.replaceState(null,'',hash);
    for (const btn of document.querySelectorAll('[data-cell]')) btn.setAttribute('aria-pressed',+btn.dataset.cell===cell.id);
    document.querySelectorAll('#families thead th').forEach((th,i)=>th.classList.toggle('active',i===cell.p+1));
    document.querySelectorAll('#matrix th').forEach((th,i)=>th.classList.toggle('active',i===cell.row));
    const v=mesh.vertices.length, f=mesh.faces.length;
    $('stats').innerHTML=[[v,'vertices'],[v+f-2,'edges'],[f,'faces']].map(([q,l])=>'<span><strong>'+q+'</strong> '+l+'</span>').join('');
    $('solid').setAttribute('aria-label',belt[cell.row]+', '+plur(core.R.length,'tip')+', '+plur(k,'opening')+', type '+num(n));
    renderChoices();
    $('prev').disabled=n===1;
    $('next').disabled=n===cell.total;
    $('type-input').innerHTML='<label class="count-input">Type <input aria-label="Type number in this cell"> of '+num(cell.total)+'</label>';
    setNumber($('type-input').querySelector('input'),n,cell.total,x=>choose(cell,x));
    if (reframe) View.reset();
    View.show(recipe,mesh,edit);
    F.pager();
  }
  function changeCore(core,opening) {
    if (core===state.core) return;
    if (!core.match.size) return announce('No types with these tips match the face filter.');
    const target=(opening??state.mask) & core.available;
    const m=valid(core,target) ? target : completion(core,target,target);
    const cell=cells[core.cell], n=core.start+rank(core,m);
    if (opening==null && !F.ok(cell.base+n)) {
      choose(cell,core.match.first);
      return announce('Showing the first matching opening pattern for these tips.');
    }
    if (!F.allow(cell.base+n)) return;
    choose(cell,n,m);
    if (m!==target) announce('Showing the nearest valid pattern for these tips.');
    return true;
  }
  // Restoring a node can change the representative of this seam. Transport
  // the existing contacts by the same symmetry that carries the tips.
  function toggleTip(i) {
    const {core,mask}=state, join=joins[core.join];
    const tips=core.R.includes(i)?core.R.filter(v=>v!==i):core.R.concat(i);
    for (const g of join.cores[0].group) {
      const next=join.cores.find(c=>c.R.length===tips.length && tips.every(v=>c.R.includes(g[v])));
      if (!next) continue;
      if (changeCore(next,RotIndex.move(mask,g)) && g[i]!==i) announce('Equivalent placement shown with the new labels.');
      return;
    }
  }
  function renderChoices() {
    const {cell,core}=state, join=joins[core.join];
    $('selectors').replaceChildren();
    if (cell.kind==='seam') {
      const sel=field('','Seam pattern');
      sel.innerHTML='<button class="pick" id="seamPick" aria-haspopup="dialog" aria-label="Choose seam pattern, current '+join.word+'">'+
        strip(join)+'<span>'+plur(join.shifts.length,'shift')+'</span>'+icon('down')+'</button>';
      $('seamPick').onclick=seamChoices;
    } else {
      const desc=document.createElement('p');
      desc.className='belt-desc';
      desc.innerHTML=diagram(cell.row)+'<span><strong>'+belt[cell.row]+'</strong><br>'+explanations[cell.row]+'</span>';
      $('selectors').append(desc);
    }
    const pool=cell.list.filter(c=>c.join===core.join);
    const tip=field('','Restored tips');
    const tipLabels=tipText(core);
    tip.innerHTML=pool.length===1 ? '<span class="single-option">'+tipLabels+'</span>' :
      '<button id="tipPick" class="pick" aria-haspopup="dialog" aria-label="Choose restored tips, current '+tipLabels+'"><span>'+tipLabels+'</span>'+icon('down')+'</button>';
    if ($('tipPick')) $('tipPick').onclick=tipChoices;
    renderOpenings(state,recipe);
  }
  function seamChoices() {
    const {cell,core}=state, groups=new Map();
    let count=0;
    for (const join of joins.filter(j=>j.kind==='seam')) {
      const pool=cell.list.filter(c=>c.join===join.id);
      if (!pool.length) continue;
      count++;
      const title=plur(join.shifts.length,'shift');
      const types=sum(pool.map(c=>c.match.size));
      if (!groups.has(title)) groups.set(title,[]);
      groups.get(title).push({
        html:strip(join)+'<small>'+num(types)+(types===1?' type':' types')+'</small>',
        active:join.id===core.join,
        action:()=>changeCore(pool.find(c=>tipText(c)===tipText(core)) || pool[0])
      });
    }
    groupedChoices(plur(count,'seam pattern'),'Read positions 0 to 4 from left to right. A dot keeps a common edge. A blue + shifts toward the upper cap and a green − toward the lower. Counts include all tips and openings in this cell.',groups);
  }
  function tipChoices() {
    const {cell,core}=state, groups=new Map();
    for (const c of cell.list.filter(c=>c.join===core.join)) {
      const count=c.R.length-cell.p, label=plur(count,'lateral tip');
      if (!groups.has(label)) groups.set(label,[]);
      groups.get(label).push({
        html:'<strong>'+tipText(c)+'</strong><small>'+num(c.match.size)+(c.match.size===1?' type':' types')+'</small>',
        active:c===core,action:()=>changeCore(c)
      });
    }
    groupedChoices('Restored tips','U and L are the upper and lower poles. A number names a lateral position on that cap. Restoring a tip removes its incident contacts. Symmetry-equivalent choices appear once.',groups);
  }
  $('prev').onclick=()=>choose(state.cell,state.n-1);
  $('next').onclick=()=>choose(state.cell,state.n+1);
  $('random').onclick=()=>{
    const n=1+Math.floor(Math.random()*(state.cell.total-1));
    choose(state.cell,n>=state.n?n+1:n);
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
      ['Join',belt[cell.row]], ...(core.word?[['Seam',strip(joins[core.join])],['Shifted positions',describe(shifts)]]:[]),
      ['Restored tips',tipText(core)],['Open contacts',k+' of '+core.sites.length],['Upper',describe(opened.filter(i=>i<10).map(edge))],
      ['Lower',describe(opened.filter(i=>i>=10).map(edge))],[F.active?'Matching pattern':'Pattern',num(patterns.index(n)+1)+' of '+num(patterns.size)],
      ['Core symmetries',core.symmetry]
    ];
    modal('Type '+num(n)+' of '+num(cell.total),
      '<div class="global"><label>Family number <input id="familyNum" inputmode="numeric" aria-label="Type number across all paired rotundas" value="'+num(n+cell.base)+'"> of '+num(total)+'</label><button class="bordered" id="jump">Go</button></div>'+
      '<dl class="properties">'+values.map(([key,val])=>'<dt>'+key+'</dt><dd>'+val+'</dd>').join('')+'</dl>'+
      '<h3>Displayed realization</h3><p>The model shows one convex realization. Edge lengths vary to close every face with the specified angles. Coordinates are numerical, centered at the mean of the vertices. Facet cycles run in outward order.</p>'+
      table('Vertex coordinates',['ID','x','y','z'],mesh.vertices.map(pt=>pt.map(x=>Number(x.toFixed(6)))))+
      table('Facet cycles',['ID','Vertices','Angle labels'],mesh.faces.map(f=>[f.v.join(' '),f.angles.join(' ')]))+
      '<p class="footnote">Angle label <i>k</i> means 180° − 360°/<i>k</i>.</p>'+
      '<button id="download" class="bordered">'+icon('download')+'Download JSON</button>');
    const input=$('familyNum');
    input.onfocus=()=>input.select();
    $('jump').onclick=()=>{
      const raw=input.value.replace(/[,\s]/g,'');
      const q=Number(raw);
      if (!/^\d+$/.test(raw)||q<1||q>total) {
        input.setCustomValidity('Enter a family number from 1 to '+num(total)+'.');
        input.reportValidity();
        return;
      }
      if (!F.ok(q)) {
        input.setCustomValidity('This type is excluded by the face filter.');
        input.reportValidity();
        return;
      }
      const chosen=cells.find(c=>q<=c.base+c.total);
      $('dialog').close();
      choose(chosen,q-chosen.base);
    };
    input.oninput=()=>input.setCustomValidity('');
    input.onkeydown=e=>{if (e.key==='Enter') {e.preventDefault();$('jump').click();}};
    $('download').onclick=()=>{
      const record={family:'Paired pentagonal rotundas',familyNumber:n+cell.base,join:cell.kind,restoredPoles:cell.p,cellNumber:n,
        seam:core.word||null,shiftedPositions:shifts,restoredTips:core.R.map(node),ordinaryShifts:core.S.map(node),
        openingCount:k,pattern:p+1,availableContacts:core.sites.map(edge),openingMask:mask,canonicalMask:RotIndex.canonical(core,mask),
        openContacts:opened.map(edge),nodeNames:Object.fromEntries(Array.from({length:12},(_,i)=>[20+i,node(20+i)])),
        angleConvention:'180 - 360/k degrees',...mesh};
      const a=document.createElement('a');
      a.href=URL.createObjectURL(new Blob([JSON.stringify(record,null,2)],{type:'application/json'}));
      a.download='paired-rotundas-'+(n+cell.base)+'.json';
      a.click();
      setTimeout(()=>URL.revokeObjectURL(a.href),2000);
    };
  }
  $('details').onclick=typeData;
  window.addEventListener('resize',()=>{if ($('workspace').classList.contains('map-mode')) View.drawMap();});
  AtlasUI.bindNavigation(()=>choose(cells[0],1), hash=>{
    const [kind,p,n,orientation]=hash.slice(1).split('-');
    const cell=cells.find(c=>c.kind===kind && String(c.p)===p);
    if (!cell || !/^\d+$/.test(n) || +n<1 || +n>cell.total) return false;
    choose(cell,+n,parseInt(orientation,16));
    return true;
  });
})();
