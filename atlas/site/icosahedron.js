(() => {
  'use strict';
  const {$,num,icon,plur,announce,modal,chooser,field,setNumber}=AtlasUI;
  const {labels,edges}=IcoData;
  const {cores,total,number,start,move,lookup,placement,subset,complete,members,bit,maskOf}=IcoPatterns;
  const {ico,miniature,edge}=IcoMap;
  // Keep the orbit tables untouched. Each slice maps an ordinal in a
  // filtered selector back to the type's original number.
  const F=FaceFilter;
  const ranges=new Map(cores.map(c=>[c,F.range(c.first,c.types)]));
  const eligible=cores.filter(c=>ranges.get(c).size);
  const openings=(c,r)=>F.range(start(c,r),c.by_openings[r]);
  const groups=Array.from({length:13},(_,i)=>eligible.filter(c=>c.cut.length===i));
  const rules={free:'Free openings',balance:'Balance rule',cycles:'Cycle rule'};
  const title=c=>c.cut || 'None';
  const editView=()=>$('workspace').classList.contains('map-mode');
  let state,recipe,mesh;
  function showWorkspace() {
    if(matchMedia('(max-width:900px)').matches) $('workspace').scrollIntoView({block:'nearest'});
  }
  function openDialog(mode,heading,html) {
    modal(heading,html);
    $('dialog').dataset.mode=mode;
  }
  for(const base of [0,7]) {
    const column=document.createElement('div');
    column.className='cut-column';
    column.innerHTML='<div class="cut-row cut-head" aria-hidden="true"><span>Cuts</span><span>Patterns</span><span>Types</span></div>';
    for(let k=base;k<=Math.min(base+6,12);k++) {
      const row=document.createElement('button'), list=groups[k], count=list.reduce((a,c)=>a+ranges.get(c).size,0);
      row.className='cut-row';
      row.disabled=!count;
      row.dataset.cuts=k;
      row.innerHTML='<strong>'+k+'</strong><span>'+list.length+'</span><span>'+num(count)+'</span>';
      row.setAttribute('aria-label',plur(k,'cut')+', '+plur(list.length,'cut pattern')+', '+num(count)+(count===1?' type':' types'));
      row.title=row.getAttribute('aria-label');
      row.onclick=()=>{
        if(state.ref.cut.length===k) return cutGallery(false);
        choose(ranges.get(list[0]).first);
        showWorkspace();
      };
      column.append(row);
    }
    $('cutCounts').append(column);
  }
  const all=document.createElement('button');
  all.id='allCuts';
  all.innerHTML=icon('gallery')+(eligible.length===1?'1 pattern':'All '+plur(eligible.length,'pattern'));
  all.onclick=()=>cutGallery(true);
  $('cutCounts').lastChild.append(all);

  function choose(n,cut,mask) {
    if(!F.allow(n)) return false;
    const item=lookup(n);
    const trial=cut!=null && mask!=null && number(cut,mask)===n;
    const frame=placement(trial?cut:item.ref.cut);
    const shown=trial?mask:item.mask;
    mesh=IcoGeometry.build(frame.core,shown);
    state={...item,...frame,n,mask:shown};
    recipe={contactMap:IcoMap,core:state.core,mask:shown,draft:null,closeOpening,toggleCut};
    $('draft').hidden=true;
    $('status').hidden=true;
    const suffix=shown!==item.mask || frame.core.cut!==item.ref.cut?
      '-'+frame.core.cut+'-'+shown.toString(16):'';
    const hash='#type-'+n+suffix;
    if(location.hash!==hash) history.replaceState(null,'',hash);
    for (const b of document.querySelectorAll('[data-cuts]')) b.setAttribute('aria-pressed',+b.dataset.cuts===state.core.cut.length);
    const v=mesh.vertices.length,f=mesh.faces.length;
    $('stats').innerHTML=[[v,'vertices'],[v+f-2,'edges'],[f,'faces']].map(([q,l])=>'<span><strong>'+q+'</strong> '+l+'</span>').join('');
    $('solid').setAttribute('aria-label','Icosahedron, '+plur(state.core.cut.length,'cut')+', '+plur(state.r,'opening')+', type '+num(n));
    controls();
    $('prev').disabled=n===1;
    $('next').disabled=n===total;
    $('type-input').innerHTML='<label class="count-input">Type <input aria-label="Type number"> of '+num(total)+'</label>';
    setNumber($('type-input').querySelector('input'),n,total,x=>choose(x));
    View.show(recipe,mesh,edit);
    F.pager();
    return true;
  }
  function pattern(r,i) {
    const {ref,from,core}=state;
    const n=openings(ref,r).at(i);
    choose(n,core.cut,move(from,IcoRank.unrank(ref,r,n-start(ref,r))));
  }
  function controls() {
    const {core,ref,r,mask}=state, k=core.cut.length, opts=groups[k];
    const range=openings(ref,r), count=range.size, i=range.index(state.n);
    $('selectors').replaceChildren();
    const cutRow=field('','Cut pattern');
    cutRow.innerHTML='<button class="pick" id="cutPick" aria-haspopup="dialog" aria-label="Choose cut pattern, current '+title(core)+'">'+
      ico(core.cut)+'<span><strong>'+(k===0?'Uncut':k===12?'All vertices':title(core))+'</strong><small>'+
      (opts.indexOf(ref)+1)+' of '+opts.length+' · '+plur(core.contacts.length,'contact')+'</small></span>'+icon('down')+'</button>';
    $('cutPick').onclick=()=>cutGallery(false);
    const choices=ref.by_openings.map((_,o)=>openings(ref,o).size)
      .map((n,o)=>n&&{value:o,title:o+' of '+core.contacts.length+' · '+num(n)+(n===1?' pattern':' patterns')}).filter(Boolean);
    chooser(field('','Open contacts'),'Number of open contacts',choices,r,x=>pattern(+x,0));
    const step=field('','Opening pattern');
    step.innerHTML='<div class="step"><button aria-label="Previous opening pattern">'+icon('left')+
      '</button><input aria-label="Opening pattern number"><span>of '+num(count)+'</span><button aria-label="Next opening pattern">'+icon('right')+'</button></div>';
    const [a,b]=step.querySelectorAll('button');
    a.disabled=i===0;
    b.disabled=i===count-1;
    a.onclick=()=>pattern(r,i-1);
    b.onclick=()=>pattern(r,i+1);
    setNumber(step.querySelector('input'),i+1,count,x=>pattern(r,x-1));
    $('selection').innerHTML='<button id="previewMap" title="Edit on map" aria-label="Edit the displayed contacts">'+miniature(core,mask)+'</button>'+
      '<div class="summary"><button class="plain" id="rule" aria-haspopup="dialog">'+rules[core.rule]+'<span>?</span></button>'+
      '<button class="plain" id="edit">'+icon('map')+'Edit on map</button></div>'+
      '<button class="bordered" id="browse">'+icon('gallery')+'Browse patterns</button>';
    $('previewMap').onclick=$('edit').onclick=()=>{View.switchTo(true);showWorkspace();};
    $('rule').onclick=showRule;
    $('browse').onclick=gallery;
  }
  function cutGallery(showAll) {
    const k=state.ref.cut.length;
    openDialog('cuts',showAll?(eligible.length===1?'1 cut pattern':'All '+plur(eligible.length,'cut pattern')):plur(k,'cut')+' · '+plur(groups[k].length,'pattern'),
      '<p>Blue dots mark cut vertices. '+(F.active?'Select a pattern to see its first matching type.':'Each pattern starts with all contacts closed.')+'</p>');
    for(const [j,list] of groups.entries()) {
      if(!list.length || (!showAll && j!==k)) continue;
      const section=document.createElement('section');
      section.innerHTML=(showAll?'<h3>'+plur(j,'cut')+'</h3>':'')+'<div class="cut-gallery"></div>';
      for (const c of list) {
        const b=document.createElement('button'), range=ranges.get(c);
        b.setAttribute('aria-pressed',state.ref===c);
        b.innerHTML=ico(c.cut)+'<strong>'+(title(c)==='None'?'Uncut':c.cut)+'</strong><span>'+plur(c.contacts.length,'contact')+
          '</span><span>'+num(range.size)+(range.size===1?' type':' types')+'</span>';
        b.title=rules[c.rule];
        b.onclick=()=>{$('dialog').close();choose(range.first);showWorkspace();};
        section.lastChild.append(b);
      }
      $('content').append(section);
    }
    $('dialog').scrollTop=0;
  }
  function gallery() {
    const {core,ref,r,from}=state, range=openings(ref,r), count=range.size, i=range.index(state.n), per=12;
    openDialog('gallery','Opening patterns',
      '<div class="filters"><span>'+plur(r,'open contact')+' · '+num(count)+(count===1?' pattern':' patterns')+'</span>'+
      '<span class="muted">Cuts · '+title(core)+'</span></div><div id="thumbs"></div><div class="page-row"></div>');
    function page(n) {
      const thumbs=$('thumbs'), pages=Math.ceil(count/per);
      thumbs.replaceChildren();
      for(let j=n*per;j<Math.min(count,(n+1)*per);j++) {
        const b=document.createElement('button');
        b.setAttribute('aria-pressed',i===j);
        b.setAttribute('aria-label','Pattern '+num(j+1));
        const mask=move(from,IcoRank.unrank(ref,r,range.at(j)-start(ref,r)));
        b.innerHTML=miniature(core,mask)+'<span>'+num(j+1)+'</span>';
        b.title=members(mask).join(', ')||'All contacts closed';
        b.onclick=()=>{$('dialog').close();pattern(r,j);showWorkspace();};
        thumbs.append(b);
      }
      const bar=document.querySelector('.page-row');
      bar.innerHTML='<button class="square bordered" aria-label="Previous page">'+icon('left')+'</button>'+
        '<label class="count-input">Page <input aria-label="Pattern gallery page"> of '+num(pages)+'</label>'+
        '<button class="square bordered" aria-label="Next page">'+icon('right')+'</button>';
      const [prev,next]=bar.querySelectorAll('button');
      prev.disabled=n===0;
      next.disabled=n+1===pages;
      prev.onclick=()=>page(n-1);
      next.onclick=()=>page(n+1);
      setNumber(bar.querySelector('input'),n+1,pages,x=>page(x-1));
    }
    page(Math.floor(i/per));
  }

  function showRule() {
    const {core,mask}=state;
    let html='';
    const mark=e=>'<span class="contact-label'+(bit(e)&mask?' lit':'')+'">'+e+'</span>';
    if(core.rule==='free') {
      html=core.contacts.length?'<p>Any subset of the '+plur(core.contacts.length,'contact')+
        ' can open. Orange marks the current openings.</p><div class="edge-group">'+core.contacts.map(mark).join('')+'</div>':
        '<p>No two cut vertices are adjacent. Cut both ends of an edge to create a contact.</p>';
    } else if (core.rule==='balance') {
      html='<p>Both groups must have an opening, or both must be closed. The numbers of openings can differ. Orange marks open contacts.</p>';
      for (const [name,list] of [['Group P',core.P],['Group N',core.N],['Unrestricted',core.contacts.filter(e=>!core.P.includes(e)&&!core.N.includes(e))]]) {
        if(list.length) html+='<h3>'+name+' · '+list.filter(e=>mask&bit(e)).length+' open</h3><div class="edge-group">'+list.map(mark).join('')+'</div>';
      }
    } else {
      const axes=[0,1,2,3,4,5];
      const pair=(i,j)=>edges.find(e=>core.arcs[e][0]===i && core.arcs[e][1]===j);
      html='<p>Each contact runs from its row to its column. Each orange entry needs an orange path back. For instance, 01 goes from 5 to 3 and 9A goes from 3 to 5. Those two contacts can open together.</p>'+
        '<table class="arcs" aria-label="From row to column"><thead><tr><th></th>'+axes.map(i=>'<th>'+i+'</th>').join('')+'</tr></thead><tbody>'+
        axes.map(i=>'<tr><th>'+i+'</th>'+axes.map(j=>'<td>'+(i===j?'–':mark(pair(i,j)))+'</td>').join('')+'</tr>').join('')+
        '</tbody></table><p>The six numbers refer to pairs of opposite icosahedral vertices. The two characters in each cell name the ends of the contact.</p>';
    }
    modal(rules[core.rule],html+'<button class="bordered" id="inspectMap">'+icon('map')+'Edit on map</button>');
    $('inspectMap').onclick=()=>{$('dialog').close();$('edit').click();};
  }
  function apply(cut,mask,message) {
    const n=number(cut,mask);
    if(n==null) throw Error('Invalid selection');
    const old=state;
    if(!choose(n,cut,mask)) return;
    if(message) announce(message,()=>choose(old.n,old.core.cut,old.mask));
  }
  const changes=(from,to)=>edges.flatMap((e,i)=>(from^to)&(1<<i)?[(bit(e)&to?'Open ':'Close ')+edge(i)]:[]);
  function confirmChanges(heading,reason,extra,action,alternative) {
    const prev=state;
    modal(heading,'<p>'+reason+'</p>'+extra.map(x=>'<div class="extra-change">'+x+'</div>').join('')+
      '<div class="close-actions">'+(alternative?'<button class="plain" id="editClosure">Edit on map</button>':'')+
      '<button class="bordered" id="cancelClosure">Cancel</button><button id="applyClosure">Apply changes</button></div>');
    $('cancelClosure').onclick=()=>$('dialog').close();
    if(alternative) $('editClosure').onclick=()=>{$('dialog').close();if(prev===state) alternative();};
    $('applyClosure').onclick=()=>{$('dialog').close();if(prev===state) action();};
  }
  function closeOpening(i) {
    const {core,mask}=state;
    const target=mask&~(1<<i), result=subset(core,target);
    const commit=()=>apply(core.cut,result,'Closed '+edge(i)+' · '+plur(members(result).length,'open contact'));
    if (target===result) return commit();
    const reason=core.rule==='cycles'?'Some openings would lose their directed return paths.':'One group would have openings and the other would have none.';
    confirmChanges('Close '+edge(i)+'?',reason+' To avoid new openings, also make the following changes.',
      changes(target,result),commit,()=>{View.switchTo(true);edit(i);});
  }
  function toggleCut(i) {
    const {core,mask}=state, v=labels[i], remove=core.cut.includes(v);
    const cut=remove?core.cut.replace(v,''):[...core.cut,v].sort().join('');
    const next=placement(cut).core;
    const remaining=mask&maskOf(next.contacts), result=subset(next,remaining);
    const commit=()=>apply(cut,result,(remove?'Restored vertex ':'Cut vertex ')+v);
    if(result===mask) return commit();
    confirmChanges((remove?'Restore vertex ':'Cut vertex ')+v+'?',
      'Keeping the other cuts in place requires these additional closures.',changes(mask,result),commit);
  }
  function clearDraft() {
    recipe.draft=null;
    $('draft').hidden=true;
    if(editView()) View.drawMap();
  }
  function edit(i) {
    const {core,mask}=state;
    $('status').hidden=true;
    const trial=(recipe.draft??mask)^(1<<i);
    if(trial===mask) return clearDraft();
    if(IcoRank.valid(core,trial)) return apply(core.cut,trial,plur(members(trial).length,'open contact'));
    recipe.draft=trial;
    const next=complete(core,mask,trial);
    recipe.blocked=next==null;
    $('draft').hidden=false;
    $('complete').hidden=next==null;
    if(next!=null) {
      const list=changes(trial,next);
      $('complete').title=list.join(', ');
      $('complete').textContent=list.length===1?list[0]:'Review '+plur(list.length,'change');
      const commit=()=>apply(core.cut,next,plur(members(next).length,'open contact'));
      $('complete').onclick=list.length===1?commit:()=>confirmChanges('Complete pattern?',
        'These changes keep your edits and give a valid pattern.',list,commit);
    }
    View.drawMap();
  }
  function details() {
    const {core,ref,n,mask,r,i,to}=state;
    function table(label,heads,rows) {
      return '<details><summary>'+label+' ('+rows.length+')</summary><table><thead><tr>'+heads.map(t=>'<th>'+t+'</th>').join('')+
        '</tr></thead><tbody>'+rows.map((a,j)=>'<tr><td>'+j+'</td>'+a.map(x=>'<td>'+x+'</td>').join('')+'</tr>').join('')+'</tbody></table></details>';
    }
    const cuts=core.cut.length, range=openings(ref,r);
    const props=[['Cut vertices',cuts+' of 12'],['Cut pattern',groups[cuts].indexOf(ref)+1+' of '+groups[cuts].length],
      ['Displayed cuts',title(core)],['Available contacts',core.contacts.length],['Open contacts',r],
      ['Opened edges',members(mask).join(', ')||'None'],['Opening pattern',num(range.index(n)+1)+' of '+num(range.size)],
      ['Opening rule',rules[core.rule]],['Core symmetries',core.stabilizer]];
    if(core!==ref) props.push(['Representative cuts',title(ref)]);
    modal('Type '+num(n)+' of '+num(total),
      '<dl class="properties">'+props.map(([k,v])=>'<dt>'+k+'</dt><dd>'+v+'</dd>').join('')+'</dl>'+
      '<h3>Displayed realization</h3><p>'+(mask?'The edge lengths adjust to close every face with the specified angles. The coordinates are centered at the vertex mean.':'The original icosahedron has unit edges. Each cut passes through the five incident edge midpoints.')+' Face cycles run in outward order.</p>'+
      table('Vertex coordinates',['ID','x','y','z'],mesh.vertices.map(p=>p.map(a=>Number(a.toFixed(6)))))+
      table('Facet cycles',['ID','Vertices','Angle labels'],mesh.faces.map(f=>[f.v.join(' '),f.angles.join(' ')]))+
      '<p class="footnote">Angle label <i>k</i> means 180° − 360°/<i>k</i>.</p>'+
      '<button class="bordered" id="download">'+icon('download')+'Download JSON</button>');
    $('download').onclick=()=>{
      const record={family:'Midpoint cuts of the icosahedron',familyNumber:n,cutCount:cuts,cutPattern:cores.filter(c=>c.cut.length===cuts).indexOf(ref)+1,
        cut:core.cut,representativeCut:ref.cut,openingCount:r,openingPattern:i+1,openingMask:mask,
        canonicalMask:IcoRank.canonical(ref,move(to,mask)),openContacts:members(mask),availableContacts:core.contacts,
        rule:core.rule,P:core.P,N:core.N,arcs:core.arcs,labels,hostEdges:edges,angleConvention:'180 - 360/k degrees',...mesh};
      const a=document.createElement('a');
      a.href=URL.createObjectURL(new Blob([JSON.stringify(record,null,2)],{type:'application/json'}));
      a.download='icosahedral-cuts-'+n+'.json';
      a.click();
      setTimeout(()=>URL.revokeObjectURL(a.href),1500);
    };
  }
  function openLink(hash) {
    const m=/^#type-(\d+)(?:-([0-9AB]*)-([0-9a-f]{1,8}))?$/.exec(hash);
    if(!m || +m[1]<1 || +m[1]>total) return false;
    if(m[2]!=null && [...new Set(m[2])].sort().join('')===m[2] && parseInt(m[3],16)<2**30)
      choose(+m[1],m[2],parseInt(m[3],16));
    else choose(+m[1]);
    return true;
  }
  $('prev').onclick=()=>choose(state.n-1);
  $('next').onclick=()=>choose(state.n+1);
  $('random').onclick=()=>{
    const n=1+Math.floor(Math.random()*(total-1));
    choose(n>=state.n?n+1:n);
  };
  $('details').onclick=details;
  for (const id of ['model','tiles']) $(id).addEventListener('click',clearDraft);
  $('revert').onclick=clearDraft;
  AtlasUI.bindNavigation(()=>choose(1),openLink);
})();
