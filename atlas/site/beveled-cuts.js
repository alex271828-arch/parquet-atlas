(() => {
  'use strict';
  const {$,icon,num,plur,modal,setNumber,field,chooser,announce}=AtlasUI;
  const {labels,edges}=IcoData;
  const {cores,total,lookup,placement,number,move,members,maskOf,bit,valid,start,unrank}=BiIndex;
  const {edge,miniature}=BiMap;
  const types=n=>num(n)+(n===1?' type':' types');
  // The type and core numbers stay fixed. Apply the selection to the
  // contiguous intervals of types for each core and number of openings.
  const F=FaceFilter;
  const ranges=new Map(cores.map(c=>[c,F.range(c.first,c.types)]));
  const eligible=cores.filter(c=>ranges.get(c).size);
  const openings=(c,r)=>F.range(start(c,r),c.by_openings[r]);
  const sum=list=>list.reduce((s,c)=>s+ranges.get(c).size,0);
  const showCuts=c=>c.cut||'None';
  const ruleName=c=>!c.contacts.length?'No contacts':({free:'Free openings',required:'Required group',balance:'Balance rule'})[c.rule];
  const editView=()=>$('workspace').classList.contains('map-mode');
  const showWorkspace=()=>{if(matchMedia('(max-width:900px)').matches) $('workspace').scrollIntoView({block:'nearest'});};
  const tags=bevels=>'<span class="bar-list">'+bevels.map(e=>'<b>'+e+'</b>').join('')+'</span>';
  const origin=ref=>ref.sector==='C6'?'C₆':ref.sector||'B';
  const cells=[], groups=new Map();
  const cellId=c=>6*c.cut.length+c.bevels.length-1;
  let state,recipe,mesh,focus=0;
  for (const ref of eligible) {
    if (!groups.has(ref.cut)) groups.set(ref.cut,[]);
    groups.get(ref.cut).push(ref);
  }
  for (let k=0;k<=10;k++) {
    const tr=$('matrix').insertRow();
    tr.innerHTML='<th scope="row">'+k+'</th>';
    for(let b=1;b<=6;b++) {
      const id=cells.length, list=eligible.filter(c=>cellId(c)===id);
      const cell={k,b,list,cuts:[...new Set(list.map(c=>c.cut))],id};
      cells.push(cell);
      const td=tr.insertCell();
      const label=plur(k,'cut')+', '+plur(b,'bevel');
      if (!list.length) {
        td.textContent='—';
        td.title=F.active&&cores.some(c=>cellId(c)===id)?'No types match the face filter.':
          k+2*b>12?'Each bevel needs two uncut vertices.':'No realizable placement with these counts.';
        td.setAttribute('aria-label',label+', no types');
        continue;
      }
      const button=document.createElement('button');
      button.setAttribute('data-cell',id);
      button.textContent=num(sum(list));
      button.title=[label,plur(cell.cuts.length,'cut pattern'),plur(list.length,'core'),types(sum(list))].join(', ');
      button.setAttribute('aria-label',button.title);
      button.onclick=()=>{
        if (state.cell!==cell) {
          const same=list.filter(c=>c.cut===state.ref.cut);
          if (same.length) choosePlacement(same[0]);
          else choose(ranges.get(list[0]).first);
        }
        showWorkspace();
      };
      td.append(button);
    }
  }
  function choose(n,cut,bevels,mask) {
    if (!F.allow(n)) return false;
    const item=lookup(n);
    const trial=cut!=null && mask!=null && number(cut,bevels,mask)===n;
    const frame=trial?placement(cut,bevels):placement(item.ref.cut,item.ref.bevels);
    const shown=trial?mask:item.mask, {core,ref}=frame;
    const reframe=!state || maskOf(state.core.bevels)!==maskOf(core.bevels);
    const cell=cells[cellId(ref)], options=cell.list.filter(c=>c.cut===ref.cut);
    mesh=BiGeometry.build(core,shown);
    state={...item,...frame,cell,options,n,mask:shown};
    recipe={contactMap:BiMap,core,mask:shown,draft:null,closeOpening,toggleCut,toggleBevel,bevelOptions};
    $('draft').hidden=$('status').hidden=true;
    const suffix=shown!==item.mask || core!==ref ?
      '-'+core.cut+'-'+maskOf(core.bevels).toString(16)+'-'+shown.toString(16):'';
    const hash='#type-'+n+suffix;
    if (location.hash!==hash) history.replaceState(null,'',hash);
    for (const button of document.querySelectorAll('[data-cell]'))
      button.setAttribute('aria-pressed',+button.dataset.cell===cell.id);
    document.querySelectorAll('#matrix th').forEach((th,j)=>th.classList.toggle('active',j===cell.k));
    document.querySelectorAll('#bevelHeaders th').forEach((th,j)=>th.classList.toggle('active',j+1===cell.b));
    const v=mesh.vertices.length,f=mesh.faces.length;
    $('stats').innerHTML=[[v,'vertices'],[v+f-2,'edges'],[f,'faces']].map(([q,l])=>'<span><strong>'+q+'</strong> '+l+'</span>').join('');
    $('solid').setAttribute('aria-label','Icosahedron, '+plur(cell.k,'cut')+', '+plur(cell.b,'bevel')+', '+plur(item.r,'opening')+', type '+num(n));
    controls();
    $('prev').disabled=n===1;
    $('next').disabled=n===total;
    $('type-input').innerHTML='<label class="count-input">Type <input aria-label="Type number"> of '+num(total)+'</label>';
    setNumber($('type-input').querySelector('input'),n,total,x=>choose(x));
    View.show(recipe,mesh,edit);
    if (reframe) {
      focus=0;
      View.reset();
    }
    const face=$('focusBevel');
    const hint=()=>{face.title='Face bevel '+core.bevels[focus];};
    hint();
    face.onclick=()=>{
      View.focusBevel(edges.indexOf(core.bevels[focus]));
      focus=(focus+1)%cell.b;
      hint();
    };
    F.pager();
    return true;
  }
  function pattern(r,i) {
    const {ref,from,core}=state;
    const n=openings(ref,r).at(i);
    choose(n,core.cut,core.bevels,move(from,unrank(ref,r,n-start(ref,r))));
  }
  function controls() {
    const {core,ref,cell,options,r,mask}=state;
    $('corePick').innerHTML='Core '+num(ref.number)+(F.active?'':' of '+num(cores.length))+icon('down');
    if (F.active) $('corePick').title='Browse '+plur(eligible.length,'matching core');
    $('corePick').onclick=coreGallery;
    $('selectors').replaceChildren();
    function pick(id,label,value,html,index,size,open) {
      const wrap=field('',label);
      wrap.innerHTML='<button class="pick" id="'+id+'" aria-haspopup="dialog" aria-label="Choose '+label.toLowerCase()+', current '+value+'">'+
        html+'<small>'+index+' of '+size+'</small>'+icon('down')+'</button>';
      $(id).onclick=open;
    }
    pick('cutPick','Cut pattern',showCuts(core),IcoMap.ico(core.cut)+'<span>'+(core.cut||'Uncut')+'</span>',
      cell.cuts.indexOf(ref.cut)+1,cell.cuts.length,cutGallery);
    pick('bevelPick','Bevel placement',core.bevels.join(', '),tags(core.bevels),
      options.indexOf(ref)+1,options.length,bevelGallery);
    if (core.contacts.length) {
      const choices=ref.by_openings.map((_,o)=>openings(ref,o).size)
        .map((n,o)=>n&&{value:o,title:o+' of '+core.contacts.length+' · '+num(n)+(n===1?' pattern':' patterns')}).filter(Boolean);
      chooser(field('','Open contacts'),'Number of open contacts',choices,r,x=>pattern(+x,0));
      const range=openings(ref,r), count=range.size, i=range.index(state.n), step=field('','Opening pattern');
      step.innerHTML='<div class="step"><button aria-label="Previous opening pattern">'+icon('left')+
        '</button><input aria-label="Opening pattern number"><span>of '+num(count)+'</span><button aria-label="Next opening pattern">'+icon('right')+'</button></div>';
      const [a,b]=step.querySelectorAll('button');
      a.disabled=i===0;
      b.disabled=i===count-1;
      a.onclick=()=>pattern(r,i-1);
      b.onclick=()=>pattern(r,i+1);
      setNumber(step.querySelector('input'),i+1,count,x=>pattern(r,x-1));
    } else {
      const row=field('','Open contacts');
      row.innerHTML='<span class="no-contacts">'+(core.cut?'No adjacent cuts':'No cut pentagons')+'</span>';
    }
    $('selection').innerHTML='<button id="previewMap" title="Edit on map" aria-label="Edit the displayed construction">'+miniature(core,mask)+'</button>'+
      '<div class="summary"><button class="plain" id="rule" aria-haspopup="dialog">'+ruleName(core)+'<span>?</span></button>'+
      '<button class="plain" id="edit">'+icon('map')+'Edit on map</button></div>'+
      '<button class="bordered" id="browse">'+icon('gallery')+(core.contacts.length?'Browse patterns':'Browse bevels')+'</button>';
    $('previewMap').onclick=$('edit').onclick=()=>{View.switchTo(true);showWorkspace();};
    $('rule').onclick=showRule;
    $('browse').onclick=core.contacts.length?openingGallery:bevelGallery;
  }

  // A page contains only the visible diagrams, even for an 87,801-pattern group.
  function dialog(mode,heading,markup) {
    modal(heading,markup);
    $('dialog').dataset.mode=mode;
  }
  function cards(size,active,item,per=12) {
    const pages=Math.ceil(size/per), grid=$('thumbs'), bar=$('pagebar');
    function page(p) {
      $('dialog').scrollTop=0;
      grid.replaceChildren();
      for (let j=p*per;j<Math.min(size,(p+1)*per);j++) {
        const {html,name,select}=item(j), btn=document.createElement('button');
        btn.setAttribute('aria-pressed',j===active);
        btn.setAttribute('aria-label',name);
        btn.title=name;
        btn.innerHTML=html;
        btn.onclick=()=>{$('dialog').close();select();showWorkspace();};
        grid.append(btn);
      }
      bar.hidden=pages===1;
      if (pages>1) {
        bar.innerHTML='<button class="square bordered" aria-label="Previous page">'+icon('left')+'</button>'+
          '<label class="count-input">Page <input aria-label="Gallery page"> of '+num(pages)+'</label>'+
          '<button class="square bordered" aria-label="Next page">'+icon('right')+'</button>';
        const [prev,next]=bar.querySelectorAll('button');
        prev.disabled=p===0;
        next.disabled=p===pages-1;
        prev.onclick=()=>page(p-1);
        next.onclick=()=>page(p+1);
        setNumber(bar.querySelector('input'),p+1,pages,x=>page(x-1));
      }
    }
    page(Math.floor(Math.max(0,active)/per));
  }
  const gridHTML='<div id="thumbs"></div><div class="page-row" id="pagebar"></div>';
  function coreGallery() {
    const filters=[['all','All cores'],['free','Free openings'],['balance','Balance rule'],
      ['required','Required group'],['later','C₆ and Z'],['none','No contacts']];
    const choices=filters.map(([name,title])=>({title,list:eligible.filter(c=>
      name==='all'||(c.contacts.length && c.rule===name)||(name==='later' && !c.in_pass_B_branch)||(name==='none'&&!c.contacts.length))})).filter(o=>o.list.length);
    dialog('cores','Browse cores','<div class="filters"><label class="select"><select id="coreFilter" aria-label="Filter cores">'+
      choices.map(({title,list},i)=>'<option value="'+i+'">'+title+' ('+num(list.length)+')</option>').join('')+
      '</select></label><label class="count-input">Go to core <input aria-label="Core number" value="'+num(state.ref.number)+'" inputmode="numeric"></label></div>'+
      '<p class="explain" role="status" id="coreNotice" hidden></p>'+gridHTML);
    const jump=$('content').querySelector('input');
    setNumber(jump,state.ref.number,cores.length,v=>{
      const range=ranges.get(cores[v-1]);
      if (!range.size) {
        $('coreNotice').textContent='No types in core '+num(v)+' match the face filter.';
        $('coreNotice').hidden=false;
        jump.value=num(state.ref.number);
        return;
      }
      $('dialog').close();choose(range.first);showWorkspace();
    });
    function filter() {
      $('coreNotice').hidden=true;
      const {list}=choices[+$('coreFilter').value];
      cards(list.length,list.indexOf(state.ref),j=>{
        const c=list[j], range=ranges.get(c);
        return {name:'Core '+num(c.number)+', '+plur(c.cut.length,'cut')+', '+plur(c.bevels.length,'bevel')+', '+types(range.size),
          html:miniature(c)+'<strong>Core '+num(c.number)+'</strong><span>'+plur(c.cut.length,'cut')+' · '+plur(c.bevels.length,'bevel')+
            '</span><span>'+types(range.size)+(c.sector?' · '+origin(c):'')+'</span>',
          select:()=>choose(range.first)};
      },8);
    }
    $('coreFilter').onchange=filter;
    filter();
  }
  function cutGallery() {
    const {cell,ref}=state;
    dialog('cuts','Cut patterns','<p class="explain">Blue dots mark the cuts. Each pattern admits '+plur(cell.b,'bevel')+
      (F.active?'. Counts include only matching types.':'. Counts include all placements and openings in this cell.')+'</p>'+gridHTML);
    cards(cell.cuts.length,cell.cuts.indexOf(ref.cut),j=>{
      const cut=cell.cuts[j],list=cell.list.filter(c=>c.cut===cut);
      return {name:'Cuts '+(cut||'none')+', '+plur(list.length,'placement')+', '+types(sum(list)),
        html:IcoMap.ico(cut)+'<strong>'+(cut||'Uncut')+'</strong><span>'+plur(list.length,'placement')+'</span><span>'+types(sum(list))+'</span>',
        select:()=>{if (cut!==ref.cut) choose(ranges.get(list[0]).first);}};
    });
  }
  function inFrame(c) {
    const bevels=members(move(state.from,maskOf(c.bevels)));
    return placement(state.core.cut,bevels).core;
  }
  function choosePlacement(c) {
    if (c===state.ref) return;
    const next=inFrame(c);
    const m=repair(next,state.mask);
    if (F.active && !F.ok(number(next.cut,next.bevels,m))) {
      // The selected placement is valid, but the previous openings are
      // excluded. Keep the displayed labels on its first matching type.
      const n=ranges.get(c).first, {from}=placement(next.cut,next.bevels);
      return choose(n,next.cut,next.bevels,move(from,lookup(n).mask));
    }
    apply(next,m,m!==state.mask?'Adjusted openings to fit the new bevels.':'');
  }
  function bevelGallery() {
    const {ref,core}=state, compatible=groups.get(ref.cut);
    const sizes=[...new Set(compatible.map(c=>c.bevels.length))];
    dialog('placements','Bevel placements',
      '<div class="filters"><span>Cut vertices · '+showCuts(core)+'</span><label class="select"><select aria-label="Bevel count for this cut" id="bevelCount">'+
      sizes.map(b=>'<option value="'+b+'"'+(b===ref.bevels.length?' selected':'')+'>'+plur(b,'bevel')+' · '+
        plur(compatible.filter(c=>c.bevels.length===b).length,'placement')+'</option>').join('')+'</select></label></div>'+
      '<p class="explain">Coral bars mark the edges widened into rectangles. Each placement appears once up to the symmetries of these cuts.</p>'+gridHTML);
    function show() {
      const list=compatible.filter(c=>c.bevels.length===+$('bevelCount').value);
      cards(list.length,list.indexOf(ref),j=>{
        const c=list[j],view=inFrame(c);
        return {name:'Bevels '+view.bevels.join(', ')+', '+types(ranges.get(c).size),
          html:miniature(view)+tags(view.bevels)+'<span>'+types(ranges.get(c).size)+'</span>',
          select:()=>choosePlacement(c)};
      },9);
    }
    $('bevelCount').onchange=show;
    show();
  }
  function openingGallery() {
    const {core,ref,r,from}=state, range=openings(ref,r), size=range.size, i=range.index(state.n);
    dialog('openings','Opening patterns','<div class="filters"><span>'+plur(r,'open contact')+' · '+num(size)+
      (size===1?' pattern':' patterns')+'</span><span class="muted">Core '+num(ref.number)+'</span></div>'+gridHTML);
    cards(size,i,j=>{
      const m=move(from,unrank(ref,r,range.at(j)-start(ref,r)));
      return {name:'Pattern '+num(j+1)+' · '+(members(m).join(', ')||'All contacts closed'),
        html:miniature(core,m)+'<span>'+num(j+1)+'</span>',select:()=>pattern(r,j)};
    });
  }

  function showRule() {
    const {core,mask}=state;
    const sets=core.rule!=='free';
    const mark=e=>'<span class="contact-label'+(mask&bit(e)?' lit':'')+'">'+e+'</span>';
    const free=core.contacts.filter(e=>!core.P.includes(e)&&!core.N.includes(e));
    let html='<div class="rule-figure">'+miniature(core,mask,true)+'</div>';
    if (!core.contacts.length) html+='<p>A contact requires two adjacent cut vertices. This core has none, so it gives a single type. Change the cut pattern to explore openings.</p>';
    else {
      html+='<p>'+({free:'Any subset of the contacts can open.',required:'At least one contact in the required group must open.',
        balance:'Open at least one contact in each group or leave both groups closed. The two groups can have different numbers of openings.'})[core.rule]+
        ' Orange marks your open contacts.</p>';
      for (const [name,list,tag] of [[core.N.length?'Group P':'Required group',core.P,core.N.length?'P':'R'],['Group N',core.N,'N'],['Free contacts',free,'']]) {
        const key=tag?'<span class="group-tag '+tag+'" aria-hidden="true">'+tag+'</span>':'';
        if (list.length) html+=(sets?'<h3>'+key+name+' · '+list.filter(e=>mask&bit(e)).length+' open</h3>':'')+
          '<div class="edge-group">'+list.map(mark).join('')+'</div>';
      }
    }
    modal(ruleName(core),html+'<button class="bordered" id="inspectMap">'+icon('map')+'Edit on map</button>');
    if (sets) BiMap.labelGroups($('content').querySelector('.host-diagram'));
    $('inspectMap').onclick=()=>{$('dialog').close();$('edit').click();};
  }

  // For an edit to S or M, try one companion opening if a group needs it.
  function repair(c,mask,admissible=valid) {
    const kept=mask&maskOf(c.contacts);
    if (admissible(c,kept)) return kept;
    const side=kept&maskOf(c.P)?c.N:c.P;
    return kept|bit(side[0]);
  }
  function complete(core,original,trial) {
    const requested=original^trial, added=trial&~original;
    if (valid(core,trial)) return trial;
    const both=maskOf(core.P)|maskOf(core.N);
    // Prefer further closures for a pure closure request.
    if (core.rule==='balance' && !added) return trial&~both;
    for (const e of core.contacts) {
      if (!(bit(e)&(requested|trial)) && valid(core,trial|bit(e))) return trial|bit(e);
    }
    if (core.rule==='balance' && !(added&both)) return trial&~both;
    return null;
  }
  function apply(c,mask,message) {
    const n=number(c.cut,c.bevels,mask);
    if (n==null) throw Error('Unregistered selection');
    const old=state;
    if (!choose(n,c.cut,c.bevels,mask)) return;
    if (message) announce(message,()=>choose(old.n,old.core.cut,old.core.bevels,old.mask));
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
    const target=mask&~(1<<i), result=complete(core,mask,target);
    const commit=()=>apply(core,result,'Closed '+edge(i)+' · '+plur(members(result).length,'open contact'));
    if (target===result) return commit();
    const reason=core.rule==='required'?'At least one other contact in the required group must open.':
      'This would leave only one group open. To close both groups, also make the following changes.';
    confirmChanges('Close '+edge(i)+'?',reason,changes(target,result),commit,()=>{View.switchTo(true);edit(i);});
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
    if(valid(core,trial)) return apply(core,trial,plur(members(trial).length,'open contact'));
    recipe.draft=trial;
    const next=complete(core,mask,trial);
    recipe.blocked=next==null;
    $('draft').hidden=false;
    $('complete').hidden=next==null;
    if(next!=null) {
      const list=changes(trial,next);
      $('complete').title=list.join(', ');
      $('complete').textContent=list.length===1?list[0]:'Review '+plur(list.length,'change');
      const commit=()=>apply(core,next,plur(members(next).length,'open contact'));
      $('complete').onclick=list.length===1?commit:()=>confirmChanges('Complete pattern?',
        'These changes keep your edits and give a valid pattern.',list,commit);
    }
    View.drawMap();
  }

  // Keep map labels fixed. All registered matchings on the requested cut
  // are transported to those labels, including symmetrical placements.
  const labelled=new Map();
  function arrangements(cut) {
    if (labelled.has(cut)) return labelled.get(cut);
    const {ref}=IcoPatterns.placement(cut);
    const choices=new Set();
    for (const g of IcoData.group) {
      if ([...ref.cut].map(v=>g[labels.indexOf(v)]).sort().join('')!==cut) continue;
      for (const c of groups.get(ref.cut)||[]) choices.add(move(g,maskOf(c.bevels)));
    }
    const list=[...choices].sort((a,b)=>a-b);
    labelled.set(cut,list);
    return list;
  }
  const bevelOptions=cut=>arrangements(cut).reduce((a,b)=>a|b,0);
  function parentLink(cut=state.core.cut) {
    const {core}=IcoPatterns.placement(cut);
    const result=repair(core,state.mask,IcoRank.valid);
    if (F.active && (!F.totals[3] || !F.acceptsMesh(IcoGeometry.build(core,result))))
      return '<div class="parent-link"><p>The unbeveled parent is excluded by the face filter.</p></div>';
    const n=IcoPatterns.number(cut,result);
    const extra=members(result^state.mask)[0];
    return '<div class="parent-link"><a href="icosahedron.html#type-'+n+'-'+cut+'-'+result.toString(16)+
      '">View without bevels '+icon('right')+'</a><p>'+(extra?'The unbeveled parent needs one more opening. This link also opens '+extra.split('').join('–')+'.':
      'The parent keeps the same opening pattern.')+'</p></div>';
  }
  function unavailable(heading,reason) {
    modal(heading,'<p>'+reason+'</p><button class="bordered" id="showPlacements">'+icon('gallery')+'Browse bevel placements</button>');
    $('showPlacements').onclick=()=>{$('dialog').close();bevelGallery();};
  }
  function updateMarks(cut,site,action,notice) {
    const {core,mask}=state;
    const old=maskOf(core.bevels), toggle=site==null?0:1<<site;
    const desired=old^toggle;
    if (!desired)
      return modal('Remove the last bevel?', '<p>This takes you to the ordinary midpoint cuts of the icosahedron.</p>'+parentLink());
    const pool=arrangements(cut).filter(m=>!toggle||!((m^desired)&toggle));
    if (!pool.length) {
      return unavailable('No compatible placement',F.active?'No compatible placement matches the face filter.':site==null?
        'These cuts leave no edge that can carry a bevel. Restore a different tip first.':
        'Every realizable placement for these cuts needs this edge. Choose a different cut pattern first.');
    }
    // Minimize collateral bevel changes, then favor a placement keeping O.
    let next,result,cost=Infinity;
    for (const m of pool) {
      const delta=32*members(m^desired).length;
      if (delta>=cost) continue;
      const candidate=placement(cut,members(m)).core, repaired=repair(candidate,mask);
      const d=delta+members(mask^repaired).length;
      if (d<cost) {cost=d; next=candidate; result=repaired;}
      if (!d) break;
    }
    const more=members(desired^maskOf(next.bevels)).map(e=>
      (next.bevels.includes(e)?'Add bevel ':'Remove bevel ')+e);
    more.push(...changes(mask,result));
    const commit=()=>apply(next,result,notice);
    if (!more.length) return commit();
    confirmChanges(action+'?','To keep the construction realizable, also make these changes.',more,commit);
  }
  function toggleCut(i) {
    const {cut}=state.core, v=labels[i], remove=cut.includes(v);
    const next=remove?cut.replace(v,''):[...cut,v].sort().join('');
    updateMarks(next,null,(remove?'Restore':'Cut')+' vertex '+v,(remove?'Restored vertex ':'Cut vertex ')+v);
  }
  function toggleBevel(i) {
    const {core}=state, remove=core.bevels.includes(edges[i]);
    updateMarks(core.cut,i,(remove?'Remove bevel ':'Place bevel ')+edge(i),(remove?'Removed bevel ':'Placed bevel ')+edge(i));
  }

  function details() {
    const {core,ref,n,mask,r,i,to}=state;
    function table(label,heads,rows) {
      return '<details><summary>'+label+' ('+rows.length+')</summary><table><thead><tr>'+heads.map(t=>'<th>'+t+'</th>').join('')+
        '</tr></thead><tbody>'+rows.map((a,j)=>'<tr><td>'+j+'</td>'+a.map(x=>'<td>'+x+'</td>').join('')+'</tr>').join('')+'</tbody></table></details>';
    }
    const {cell,options}=state;
    const cutPattern=cell.cuts.indexOf(ref.cut)+1, placementNumber=options.indexOf(ref)+1;
    const range=openings(ref,r);
    const props=[
      ['Core',num(ref.number)+' of '+num(cores.length)],
      ['Cut pattern',cutPattern+' of '+cell.cuts.length],['Cut vertices',showCuts(core)],
      ['Bevel placement',placementNumber+' of '+options.length],['Beveled edges',core.bevels.join(', ')],
      ['Open contacts',r+' of '+core.contacts.length],['Opened edges',members(mask).join(', ')||'None'],
      ['Opening pattern',num(range.index(n)+1)+' of '+num(range.size)],
      ['Opening rule',ruleName(core)],['Core symmetries',core.stabilizer],
      ['Types for this core',num(ranges.get(ref).size)],['First pass of core',origin(ref)]
    ];
    if (core!==ref) props.push(['Representative cuts',showCuts(ref)],['Representative bevels',ref.bevels.join(', ')]);
    modal('Type '+num(n)+' of '+num(total),
      '<dl class="properties">'+props.map(([k,v])=>'<dt>'+k+'</dt><dd>'+v+'</dd>').join('')+'</dl>'+
      parentLink()+'<h3>Displayed realization</h3><p>The edge lengths adjust to close each face with its specified angles. Coordinates are centered at the mean of the vertices. Face cycles run in outward order.</p>'+
      table('Vertex coordinates',['ID','x','y','z'],mesh.vertices.map(p=>p.map(a=>Number(a.toFixed(6)))))+
      table('Facet cycles',['ID','Vertices','Angle labels'],mesh.faces.map(f=>[f.v.join(' '),f.angles.join(' ')]))+
      '<p class="footnote">Angle label <i>k</i> means 180° − 360°/<i>k</i>.</p>'+
      '<button class="bordered" id="download">'+icon('download')+'Download JSON</button>');
    $('download').onclick=()=>{
      const all=cores.filter(c=>cellId(c)===cell.id);
      const allCuts=[...new Set(all.map(c=>c.cut))], placements=all.filter(c=>c.cut===ref.cut);
      const record={family:'Beveled icosahedral cuts',familyNumber:n,coreNumber:ref.number,coreId:ref.core,parentId:ref.parent,
        cutCount:cell.k,cutPattern:allCuts.indexOf(ref.cut)+1,bevelCount:cell.b,bevelPlacement:placements.indexOf(ref)+1,bevels:core.bevels,representativeBevels:ref.bevels,
        cut:core.cut,representativeCut:ref.cut,openingCount:r,openingPattern:i+1,openingMask:mask,
        canonicalMask:BiIndex.canonical(ref,move(to,mask)),openContacts:members(mask),availableContacts:core.contacts,
        coreSymmetries:core.stabilizer,firstPassOfCore:ref.sector||'B',
        rule:core.rule,P:core.P,N:core.N,labels,hostEdges:edges,angleConvention:'180 - 360/k degrees',...mesh};
      const a=document.createElement('a');
      a.href=URL.createObjectURL(new Blob([JSON.stringify(record,null,2)],{type:'application/json'}));
      a.download='beveled-icosahedral-cuts-'+n+'.json';
      a.click();
      setTimeout(()=>URL.revokeObjectURL(a.href),1500);
    };
  }
  function openLink(hash) {
    const m=/^#type-(\d+)(?:-([0-9AB]*)-([0-9a-f]{1,8})-([0-9a-f]{1,8}))?$/.exec(hash);
    if (!m || +m[1]<1 || +m[1]>total) return false;
    if(m[2]!=null && [...new Set(m[2])].sort().join('')===m[2] && parseInt(m[3],16)<2**30 && parseInt(m[4],16)<2**30)
      choose(+m[1],m[2],members(parseInt(m[3],16)),parseInt(m[4],16));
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
