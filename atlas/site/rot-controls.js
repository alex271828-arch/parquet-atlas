// The two rotunda chapters have different core selectors, but use the
// same wheel labels, gallery, and contact editing and closure actions.
function RotControls(map,choose) {
  'use strict';
  const { $, icon, num, sum, announce, plur, setNumber, field, chooser, modal }=AtlasUI;
  const { masks, popcount, valid, rank }=RotIndex;
  const { node, edge, miniature }=map;
  const F=FaceFilter;
  let state,recipe;
  const tipText = c => c.R.slice().sort((a,b)=>Number(a<30)-Number(b<30)).map(node).join(' · ') || 'None';
  const before = (c,k) => sum(c.counts.slice(0,k));
  // Paired rotundas are addressed within a cell. Beveled rotundas use
  // family-wide addresses. Keep all original offsets for map edits.
  function filterCell(cell,base=0) {
    cell.matchCount=0;
    cell.list=cell.list.filter(c=>{
      c.filterBase=base;
      c.match=F.range(c.start,c.total,base);
      cell.matchCount+=c.match.size;
      return c.match.size;
    });
  }
  const span=(c,k)=>F.range(c.start+before(c,k),c.counts[k],c.filterBase);
  function showWorkspace() {
    if (matchMedia('(max-width:900px)').matches) $('workspace').scrollIntoView({block:'nearest'});
  }
  function strip(j) {
    return '<span class="strip" aria-label="Seam '+j.word+'">'+[...j.word].map((x,i)=>
      '<b class="'+(x==='0'?'zero':x==='+'?'up':'low')+'" title="Position '+i+' · '+
      (x==='0'?'unshifted':x==='+'?'upper shift':'lower shift')+'">'+(x==='0'?'·':x==='+'?'+':'−')+'</b>').join('')+'</span>';
  }
  function renderOpenings(selection,display) {
    state=selection;
    recipe=display;
    const {cell,core,k,mask,n}=state;
    const spans=core.counts.map((_,x)=>span(core,x));
    const opts=spans.map(({size},x)=>({value:x,title:x+' of '+core.sites.length+' · '+num(size)+(size===1?' pattern':' patterns')})).filter(o=>spans[o.value].size);
    chooser(field('','Open contacts'),'Number of open contacts',opts,k,x=>choose(cell,spans[x].first));
    const count=spans[k].size, p=spans[k].index(n), pattern=field('','Opening pattern');
    pattern.innerHTML='<div class="step"><button aria-label="Previous opening pattern">'+icon('left')+
      '</button><input aria-label="Opening pattern number"><span>of '+num(count)+'</span><button aria-label="Next opening pattern">'+icon('right')+'</button></div>';
    const go=q=>choose(cell,spans[k].at(q));
    const [back,next]=pattern.querySelectorAll('button');
    back.disabled=p===0;
    next.disabled=p===count-1;
    back.onclick=()=>go(p-1);
    next.onclick=()=>go(p+1);
    setNumber(pattern.querySelector('input'),p+1,count,x=>go(x-1));
    $('selection').innerHTML='<div class="wheel-summary"><button class="wheel-pair" id="pair" title="Edit on the contact map" aria-label="Edit the displayed contacts">'+
      miniature(core,mask)+'</button><div><span class="side-counts">'+popcount(mask&1023)+' upper · '+popcount(mask>>>10)+' lower</span>'+
      '<button class="plain" id="edit">'+icon('map')+'Edit on map</button></div></div>'+
      '<button class="bordered" id="browse">'+icon('gallery')+'Browse patterns</button>';
    $('pair').onclick=$('edit').onclick=()=>{View.switchTo(true);showWorkspace();};
    $('browse').onclick=gallery;
  }
  function openDialog(title,body,mode) {
    modal(title,body);
    $('dialog').dataset.mode=mode;
  }
  function groupedChoices(title,hint,groups) {
    openDialog(title,'<p class="explain">'+hint+'</p>','choices');
    for (const [head,items] of groups) {
      const section=document.createElement('section');
      section.innerHTML='<h3>'+head+'</h3><div class="pick-grid"></div>';
      for (const {html,active,action} of items) {
        const b=document.createElement('button');
        b.innerHTML=html;
        b.setAttribute('aria-pressed',active);
        b.onclick=()=>{$('dialog').close();action();showWorkspace();};
        section.lastChild.append(b);
      }
      $('content').append(section);
    }
    $('dialog').scrollTop=0;
  }
  // The upper/lower distribution filter preserves the numbers in the
  // visible (core, opening count) list.
  function gallery() {
    const {cell,core,k}=state, range=span(core,k), p=range.index(state.n);
    const all=masks(core).subarray(before(core,k),before(core,k+1)), pageSize=12;
    const first=core.filterBase+core.start+before(core,k);
    const patterns=range.size===all.length ? all : all.filter((_,i)=>F.ok(first+i));
    const bins=Array.from({length:11},()=>[]);
    patterns.forEach((m,i)=>bins[popcount(m&1023)].push(i));
    openDialog('Opening patterns',
      '<div class="filters"><span>'+plur(k,'open contact')+' · '+num(patterns.length)+(patterns.length===1?' pattern':' patterns')+'</span>'+
      '<label class="select"><select id="balance" aria-label="Filter by upper and lower opening counts"><option value="-1">All distributions</option>'+
      bins.map((b,n)=>b.length?'<option value="'+n+'">'+n+' upper · '+(k-n)+' lower ('+num(b.length)+')</option>':'').join('')+'</select></label></div>'+
      '<div class="thumbnails" id="thumbs"></div><div class="page-row"></div>','gallery');
    let pool=null;
    function page(n) {
      const size=pool?pool.length:patterns.length, pages=Math.ceil(size/pageSize);
      const grid=$('thumbs');
      grid.replaceChildren();
      for (let j=n*pageSize;j<Math.min(size,(n+1)*pageSize);j++) {
        const i=pool?pool[j]:j;
        const b=document.createElement('button');
        b.setAttribute('aria-pressed',p===i);
        b.innerHTML=miniature(core,patterns[i])+'<span>'+num(i+1)+'</span>';
        b.setAttribute('aria-label','Pattern '+num(i+1));
        b.onclick=()=>{
          $('dialog').close();
          choose(cell,range.at(i));
          showWorkspace();
        };
        grid.append(b);
      }
      const row=document.querySelector('.page-row');
      row.innerHTML='<button class="bordered square" aria-label="Previous page">'+icon('left')+'</button>'+
        '<label class="count-input">Page <input aria-label="Pattern gallery page"> of '+num(pages)+'</label>'+
        '<button class="bordered square" aria-label="Next page">'+icon('right')+'</button>';
      const [back,next]=row.querySelectorAll('button');
      back.disabled=n===0;
      next.disabled=n+1===pages;
      back.onclick=()=>{page(n-1);row.firstChild.focus({preventScroll:true});};
      next.onclick=()=>{page(n+1);row.lastChild.focus({preventScroll:true});};
      setNumber(row.querySelector('input'),n+1,pages,x=>page(x-1));
    }
    $('balance').onchange=e=>{
      pool=bins[e.target.value]||null;
      page(0);
    };
    page(Math.floor(p/pageSize));
  }
  function applyMask(mask) {
    const {cell,core}=state;
    const i=rank(core,mask);
    if (i===-1 || !F.allow(core.filterBase+core.start+i)) return false;
    choose(cell,core.start+i,mask);
    return true;
  }
  const changesFrom=(core,from,to)=>core.sites.filter(i=>(from^to)&(1<<i))
    .map(i=>((to>>i)&1?'Open ':'Close ')+edge(i));
  function closeOpening(i) {
    const {core,mask}=state;
    if (!(mask & (1<<i))) return;
    const trial=mask & ~(1<<i);
    function commit(next) {
      if (state.core!==core || state.mask!==mask) return;
      if (!applyMask(next)) return;
      announce('Closed '+edge(i)+' · '+plur(state.k,'open contact'),()=>applyMask(mask));
    }
    if (valid(core,trial)) return commit(trial);

    // Retain as many open edges as possible without opening new ones.
    // If a constraint prevents that, propose a nearest valid replacement.
    const subset=RotIndex.closedSubset(core,trial);
    const next=subset??completion(core,mask,trial);
    const extra=next==null ? [] : changesFrom(core,trial,next);
    const reason=next==null ? 'This contact must stay open for the current core.' :
      subset==null ? 'At least one other contact must open. This option changes the fewest other contacts.' :
      'This edge cannot close alone. To avoid new openings, also close '+(extra.length===1?'the edge below.':'the edges below.');
    modal('Close '+edge(i)+'?', '<p>'+reason+'</p>'+
      extra.map(text=>'<div class="extra-change">'+text+'</div>').join('')+
      '<div class="close-actions"><button class="plain" id="editClosure">Edit on map</button>'+
      '<button class="bordered" id="cancelClosure">Cancel</button>'+
      (next==null?'':'<button id="applyClosure">'+(subset==null?'Apply changes':extra.length===1?'Close both':'Close all '+(extra.length+1))+'</button>')+'</div>');
    $('cancelClosure').onclick=()=>$('dialog').close();
    $('editClosure').onclick=()=>{
      $('dialog').close();
      if (state.core!==core || state.mask!==mask) return;
      View.switchTo(true);
      edit(i);
    };
    if (next!=null) $('applyClosure').onclick=()=>{
      $('dialog').close();
      commit(next);
    };
  }
  // A single edit may leave a cut one-sided. Preserve requested edits and
  // find the valid subset differing in the fewest other contacts.
  function completion(core,original,candidate) {
    const requested=original^candidate, free=core.available & ~requested;
    let best=null, distance=21;
    for (let change=free;change;change=(change-1)&free) {
      const cost=popcount(change);
      if (cost>=distance || !valid(core,candidate^change)) continue;
      best=candidate^change;
      distance=cost;
      if (cost===1) break;
    }
    return best;
  }
  function clearDraft() {
    recipe.draft=null;
    if ($('workspace').classList.contains('map-mode')) View.drawMap();
  }
  function edit(i) {
    $('status').hidden=true;
    const {core,mask}=state;
    const trial=(recipe.draft??mask)^(1<<i);
    if (valid(core,trial)) return applyMask(trial);
    recipe.draft=trial;
    const subset=(trial & ~mask)===0 ? RotIndex.closedSubset(core,trial) : null;
    const m=subset??completion(core,mask,trial);
    recipe.blocked=m==null;
    View.drawMap();
    $('revert').onclick=clearDraft;
    $('complete').hidden=m==null;
    if (m!=null) {
      const changes=changesFrom(core,trial,m);
      $('complete').textContent=changes.length===1?changes[0]:'Complete with '+plur(changes.length,'change');
      $('complete').title=changes.join(', ');
      $('complete').onclick=()=>applyMask(m);
    }
  }
  for (const id of ['model','tiles']) $(id).addEventListener('click',clearDraft);
  return {tipText,before,filterCell,span,showWorkspace,strip,renderOpenings,groupedChoices,closeOpening,edit,completion,changesFrom};
}
