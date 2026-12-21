(() => {
  'use strict';
  const $=id=>document.getElementById(id), q=(e,sel)=>e.querySelector(sel);
  const icon=k=>'<svg aria-hidden="true"><use href="#i-'+k+'"/></svg>';
  const fmt=n=>n.toLocaleString('en-US');
  const amount=(n,s)=>fmt(n)+' '+s+(n===1?'':'s');
  const A=Assembly, setName=m=>m?'{'+A.bits(m).join(', ')+'}':'∅';
  const names={open:'Openings',bevel:'Bevels',truncation:'Truncations',mixed:'Mixed',fixed:'Fixed'};
  function availableMode(t,cap){
    if(!cap)return 'fixed';
    if(t.mode!=='mixed')return t.mode;
    const modes=new Set(A.bits(cap).map(i=>{
      const k=t.kinds[i];
      return k.startsWith('cap')?'truncation':['axis','open','open4'].includes(k)?'open':'bevel';
    }));
    return modes.size>1?'mixed':[...modes][0];
  }
  const modeOf=r=>availableMode(r.block,A.union(r.pos.map(x=>x.cap)));
  // The drawings show the incidence of the new walls, not spherical lengths.
  const diamond='M32 5 60 30 32 55 4 30Z';
  const siteTypes={
    axis:['Diagonal','Square diagonals','One diagonal divides a four-sided chamber into two triangles. When both diagonals are available they can cross at a new fourfold node.',diamond,'M32 5V55M4 30H60'],
    pair:['Paired bevel','Paired pentagons','Add a segment in each of two adjacent pentagons. The segments meet on the common side and split the pair into four quadrilaterals.','M32 12 16 6 3 30 16 54 32 48 48 54 61 30 48 6 32 12V48','M3 30H61'],
    open:['72° opening','Opening with 72° apex angles','A diagonal divides a chamber into two triangles. Each triangle has a 72° apex opposite the new wall.',diamond,'M4 30H60'],
    open4:['90° opening','Opening with 90° apex angles','A diagonal divides a chamber into two triangles. Each triangle has a 90° apex opposite the new wall.','M32 9 53 30 32 51 11 30Z','M11 30H53'],
    bevel:['Decagonal bevel','Decagonal bevel','The two transverse walls meet on the side between two decagonal faces. On the solid this inserts a rectangular face.',diamond+'M32 5V55','M4 30H60'],
    bevel8:['Octagonal bevel','Octagonal bevel','The two transverse walls meet on the side between two octagonal faces. On the solid this inserts a rectangular face.',diamond+'M32 5V55','M4 30H60'],
    cap3:['Triangular cut','Triangular truncation','Join the three corners of a chamber to an interior node. Truncating the corresponding vertex creates a triangular face.','M32 4 60 52 4 52Z','M32 4V34L4 52M32 34 60 52'],
    cap5:['Pentagonal cut','Pentagonal truncation','Join the five corners of a chamber to an interior node. Truncating the corresponding vertex creates a pentagonal face.','M32 4 59 23 49 54 15 54 5 23Z','M32 4V31L59 23M32 31 49 54M32 31 15 54M32 31 5 23']
  };
  const examples=[
    [958,'Three operations','M022',[1,2,4],'pair'],
    [486,'Crossing diagonals','M120',[1,2],'axis'],
    [1446,'Triangular cut','M035',[1],'cap3'],
    [4,'Pentagonal cut','M048',[1],'cap5'],
    [426,'Paired pentagons','M011',[1],'pair'],
    [4653,'Octagonal bevel','M120',[1],'bevel8'],
    [4422,'Decagonal bevel','M131',[1],'bevel'],
    [2763,'90° openings','M035',[9],'open4'],
    [37,'Overlapping openings','M131',[3,6],'open'],
    [1518,'Required sites','M131',[3],'open'],
    [4774,'Thirty bevels','M131',[1],'bevel'],
    [4701,'Linked openings','M131',[7],'open']
  ];
  const featured=examples.map(t=>t[0]);
  const featuredName=id=>examples.find(([i])=>i===id)?.[1];
  function sketch(kind){
    const [,,,outline,added]=siteTypes[kind];
    return '<svg viewBox="0 0 64 60" class="sketch" aria-hidden="true"><path d="'+outline+'"/><path d="'+added+'"/></svg>';
  }
  function ranges(ids) {
    const parts=[];
    for(let i=0;i<ids.length;i++){
      const lo=ids[i];
      while(ids[i+1]===ids[i]+1)i++;
      parts.push(lo===ids[i]?String(lo):lo+'–'+ids[i]);
    }
    return parts.join(', ');
  }
  function siteGroups(block,cap) {
    const map=new Map();
    for(const i of A.bits(cap)) {
      const k=block.kinds[i];
      if(!map.has(k))map.set(k,[]);
      map.get(k).push(i);
    }
    return map;
  }
  function siteName(index) {return 'Site '+index+' · '+siteTypes[b.kinds[index]][0];}
  function siteList(mask) {
    return Array.from(siteGroups(b,mask),([key,ids])=>siteTypes[key][0]+' '+ranges(ids)).join(' · ');
  }
  function siteKey(){
    const el=$('siteKey');el.replaceChildren();el.hidden=!p.cap;
    for(const [key,ids] of siteGroups(b,p.cap)){
      const btn=document.createElement('button'),mask=A.union(ids.map(i=>1<<i));
      btn.innerHTML='<b>'+ranges(ids)+'</b> '+siteTypes[key][0];
      btn.title=siteTypes[key][2];btn.setAttribute('aria-haspopup','dialog');
      btn.onpointerenter=e=>{if(e.pointerType==='mouse')view.spotlight(mask);};
      btn.onpointerleave=btn.onblur=()=>view.spotlight(0);
      btn.onfocus=()=>{if(btn.matches(':focus-visible'))view.spotlight(mask);};
      btn.onclick=()=>{view.spotlight(0);showDetails();};
      el.append(btn);
    }
  }
  function showDetails(){
    $('siteTitle').textContent=titleOf(b)+' · '+h.code;
    $('siteSummary').textContent=amount(b.types,'PP type')+' across '+amount(b.hosts.length,'maximal fan')+'. '+
      (p.cap?'Placement '+(pos+1)+' offers '+amount(A.bits(p.cap).length,'site')+' and '+amount(gens.filter(Boolean).length,'nonempty generator')+'.':'This placement retains the bare core.');
    const info=$('siteLegend');info.replaceChildren();
    for(const [kind,ids] of siteGroups(b,p.cap)){
      const entry=document.createElement('div');
      entry.innerHTML=sketch(kind)+'<div><strong>'+siteTypes[kind][1]+'</strong><small>'+(ids.length===1?'Site ':'Sites ')+ranges(ids)+'</small><p>'+siteTypes[kind][2]+'</p></div>';
      info.append(entry);
    }
    const legacy=$('legacyRows');legacy.replaceChildren();
    const blurb=document.createElement('p');
    blurb.textContent='Each earlier core and block opens its first PP type. The matching entry for the current type is highlighted.';
    legacy.append(blurb);
    const oldId=stage!=='max'&&activeModel.valid?A.address(b,activeMask).block.id:null;
    for(let i=0;i<b.legacy.length;i++){
      const entry=document.createElement('button'),j=b.legacy[i],record=db.legacy[j];
      entry.textContent='Old C'+b.original[i]+' · B'+j+' · '+amount(record.types,'type');
      if(j===oldId)entry.setAttribute('aria-current','true');
      entry.onclick=()=>{$('siteDialog').close();openCore({key:'legacy',n:j},true).catch(warn);};
      legacy.append(entry);
    }
    $('legacy').open=!p.cap;
    dialog('siteDialog');
  }
  function buildExamples(){
    for(const [id,label,code,which,kind] of examples){
      const btn=document.createElement('button'),entry=document.createElement('button');
      const activate=()=>{
        const f=db.hosts[code],r=f.routes.find(t=>t.id===id);
        const i=r.pos.findIndex(x=>which.every(g=>A.generators(r.block,x).includes(g)));
        if(i<0)throw new Error('Example unavailable on '+code+'.');
        choose(f,r,i,which);
      };
      btn.textContent='C'+id+' · '+label;
      btn.onclick=()=>{$('help').close();activate();};
      $('examples').append(btn);
      const caption=id===958?'Try 0 for a diagonal, 2 for paired pentagons and 3 for an opening.':
        id===1518?'The bare core cannot close with positive edge lengths. Both generators restore sites 0 and 1.':
        id===4774?'Combine any subset of thirty independent sites. The symmetry of the core identifies equivalent choices.':
        id===4701?'Choose from 409 nonempty generators. Use the site filter to find a combination.':
        id===37?'Combine {0, 1} with {1, 2}. The shared opening at site 1 acts once.':siteTypes[kind][2];
      entry.innerHTML=sketch(kind)+'<span><strong>'+label+'</strong><small>'+code+' · C'+id+'</small><span>'+caption+'</span></span>';
      entry.onclick=()=>{$('operationDialog').close();activate();};
      $('exampleGrid').append(entry);
    }
  }
  // Each core has at least one placement with all its sites. Keep the entire
  // directory independent of the host currently selected in the sidebar.
  function operationBrowser() {
    const tab=$('opDirectory'),example=$('opExamples'),kind=$('opKind'),sort=$('opSort');
    const list=$('opResults'),pageSize=30,all=db.blocks.slice(1);
    const size=t=>t.gen.length-Number(t.gen.includes(0));
    const options={
      '':()=>true,expandable:t=>size(t)>0,mixed:t=>t.mode==='mixed',fixed:t=>!size(t)
    };
    const add=(key,title)=>{
      const count=all.filter(options[key]).length;
      kind.add(new Option(title+' · '+fmt(count),key));
    };
    add('','All cores');add('expandable','With nonempty generators');add('mixed','Mixed operations');add('fixed','Fixed');
    for(const option of $('mode').querySelectorAll('optgroup option')){
      const key=option.value.slice(5);
      options[key]=t=>t.kinds.includes(key);
      add(key,option.textContent);
    }
    let matches=[],page=0;
    function render(){
      resetThumbs(list);list.replaceChildren();list.scrollTop=0;
      const start=page*pageSize,end=Math.min(start+pageSize,matches.length);
      $('opPage').textContent=fmt(start+1)+'–'+fmt(end)+' of '+fmt(matches.length);
      $('opBack').disabled=!page;$('opNext').disabled=end===matches.length;
      for(const t of matches.slice(start,end)){
        const full=(1<<t.kinds.length)-1;
        const host=t.hosts.find(f=>f.routes.some(r=>r.id===t.id&&r.pos.some(x=>x.cap===full)));
        const row=host.routes.find(r=>r.id===t.id),i=row.pos.findIndex(x=>x.cap===full);
        const el=document.createElement('button');
        el.className='coreRow';el.dataset.id=t.id;el.setAttribute('aria-current',String(t===b));
        const kinds=[...new Set(t.kinds)].map(k=>siteTypes[k][0]).join(' · ');
        el.innerHTML='<canvas aria-hidden="true"></canvas><span class="cText"><strong>'+titleOf(t)+
          '</strong><small>'+(kinds||'Fixed')+'</small></span><span class="totals"><span class="mode">'+
          amount(size(t),'generator')+'</span><small>'+amount(t.types,'PP type')+' · '+host.code+'</small></span>';
        el.title=amount(t.hosts.length,'maximal fan')+' · '+amount(t.kinds.length,'site')+' · Open on '+host.code;
        el.onclick=()=>{
          const site=t.kinds.indexOf(kind.value);
          const chosen=site<0?null:[t.gen.find(g=>g&(1<<site))];
          $('operationDialog').close();
          choose(host,row,i,chosen);
        };
        list.append(el);thumb(el.firstChild,host,row.pos[i].base);
      }
    }
    function filter(){
      const score={core:t=>-t.id,gen:size,types:t=>t.types,sites:t=>t.kinds.length,hosts:t=>t.hosts.length}[sort.value];
      matches=all.filter(options[kind.value]).sort((x,y)=>score(y)-score(x));
      const gens=matches.reduce((n,t)=>n+size(t),0),types=matches.reduce((n,t)=>n+t.types,0);
      $('opCount').textContent=amount(matches.length,'core')+' · '+amount(gens,'nonempty generator')+' · '+amount(types,'PP type');
      page=0;render();
    }
    function show(directory){
      example.setAttribute('aria-pressed',String(!directory));tab.setAttribute('aria-pressed',String(directory));
      $('opSample').hidden=directory;$('opBrowse').hidden=!directory;
      $('operationDialog').scrollTop=0;
      if(directory){if(matches.length)render();else filter();}
    }
    $('opNext').onclick=()=>{page++;render();};
    $('opBack').onclick=()=>{page--;render();};
    sort.onchange=kind.onchange=filter;
    example.onclick=()=>show(false);tab.onclick=()=>show(true);
    $('operations').onclick=()=>{show(false);dialog('operationDialog');};
  }
  const nameOf=h=>h.code+(h.name?' · '+h.name:'');
  const titleOf=b=>'Core '+b.core;
  const nHost=h=>amount(h.routes.length,'core')+' · '+amount(h.total,'type');
  const catName=c=>c[0]==='m'?'Largest facet · '+c.slice(2)+' sides':c==='Shortened'?'Shortened models':'Mixed facets with 12° or 30° turns';
  let db,h,route,b,pos,p,stage,picked,gens,options,view,curId,compatible=[],activeModel,activeMask;
  let version=0, toastTimer, sideQuery=[],loaded=0,browseMaxima,fanPool,otherMode=false;
  const countList=$('coreList');
  function toast(msg) {
    $('toast').textContent=msg;$('toast').hidden=false;
    clearTimeout(toastTimer);toastTimer=setTimeout(()=>$('toast').hidden=true,3500);
  }
  function warn(e){console.error(e);toast(e.message);}
  function visibleText(o,model) {
    const line=o?.key!=null?model.lines.get(o.key):null;
    if(o&&line) {
      const index=[...model.lines.keys()].indexOf(line.key)+1;
      $('footnote').textContent='Wall '+index+' · '+(o.site>=0?siteName(o.site):'Permanent')+' · '+amount(line.arcs.length,'fine arc')+(model.valid?' · Edge '+index+' on the solid.':'');
    } else if(o?.site>=0) $('footnote').textContent=siteName(o.site)+' · '+(model.m&(1<<o.site)?'Restored':'Available');
    else $('footnote').textContent=stage==='max'?'This maximal fan has '+nHost(h)+'. Select a core to explore a coarsening.':
      stage==='core'?'The bare core retains the permanent walls. Select a generator to see the assembly.':
      (p.cap?'Hover over a generator to find its sites. ':'')+'Hover over a wall or edge to see its counterpart.';
  }
  function address() {
    const masks=[...picked].sort((x,y)=>x-y);
    const code=masks.length>8&&masks.length===gens.filter(Boolean).length?'all':masks.length>8?'g'+masks.map(g=>gens.indexOf(g).toString(36)).join('.'):masks.join('.')||'0';
    return '#'+[h.code,'C'+b.core,pos+1,stage,code].join('/');
  }
  function remember(push) {
    const hash=address();
    if(hash!==location.hash) {
      try{history[push?'pushState':'replaceState'](null,'',hash);}catch {location.hash=hash;}
    }
  }
  function currentChoice() {return A.union(picked);}
  function optimal(r) {
    return r.pos.reduce((best,v,i)=>A.bits(v.cap).length>A.bits(r.pos[best].cap).length?i:best,0);
  }
  function defaultRoute(host) {
    const f=examples.find(([, ,code])=>code===host.code);
    const pin=f&&host.routes.find(r=>r.id===f[0]&&r.pos.some(p=>p.cap));
    if(pin)return pin;
    const free=host.routes.find(r=>r.n>1&&r.nGen>=3&&r.nGen<9);
    return free||host.routes.find(r=>r.n>1)||host.routes.find(r=>r.id===host.top[0])||host.routes[0];
  }
  function choose(host,r,i,choices,s='assembly',push=true,reveal=true) {
    if(!r)r=defaultRoute(host);
    if(i==null)i=optimal(r);
    const changed=h!==host;
    h=host;route=r;b=r.block;pos=i;p=r.pos[i];stage=s;
    gens=A.generators(b,p);options=A.allUnions(gens);
    const preset=examples.find(([id,,code,gs])=>b.id===id&&h.code===code&&gs.every(g=>gens.includes(g)));
    picked=new Set(choices??preset?.[3]??[gens.find(g=>g)||0]);
    picked.delete(0);
    if(!picked.size&&!gens.includes(0)&&stage==='assembly')stage='core';
    if(changed) {
      $('hostName').textContent=nameOf(h);
      $('hostStats').textContent=h.stats[0]+' chambers · '+h.stats[1]+' walls';
      $('hostCounts').textContent=nHost(h);
      $('freeFilter').hidden=!h.expandable;
      $('fixedNote').hidden=!!h.expandable;
      $('freeCount').textContent=fmt(h.expandable);
      $('mHost').innerHTML=nameOf(h)+icon('down');
      PPDraw.thumbnail($('hostIcon'),h,h.active);
      clearFilters();
    }
    $('mCore').innerHTML='Cores · '+fmt(h.routes.length)+icon('down');
    $('genQuery').value='';$('onlyPicked').checked=false;
    configureControls();
    if(reveal||changed) {
      if(!coreFilters().includes(route))clearFilters();
      listCores(true);
    } else markSelected();
    closeSide();
    paint(true,push);
  }
  const oldCores=new Map(),oldBlocks=new Map();
  function parseCore(s) {
    const m=s.trim().replace(/,/g,'').match(/^(?:(old|legacy)\s*)?(c(?:ore)?|b(?:lock)?)?\s*#?\s*(\d+)$/i);
    if(!m)return null;
    const key=/^b/i.test(m[2]||'')?'legacy':m[1]?'original':'core';
    return {key,n:+m[3],explicit:!!(m[1]||m[2])};
  }
  function byNumber(ref){
    const row=ref.key==='legacy'?oldBlocks.get(ref.n):ref.key==='original'?oldCores.get(ref.n):db.blocks[ref.n];
    if(!row)throw new Error(ref.key==='core'?'Enter a core from C1 to C4958.':'No earlier entry with that number was found.');
    return row;
  }
  async function openCore(ref,push) {
    const block=byNumber(ref);
    if(ref.key!=='core'){
      const i=block[ref.key].indexOf(ref.n);
      const row=db.legacy[block.legacy[i]],target=await A.locate(row.start,h);
      choose(target.host,target.route,target.i,target.chosen,'assembly',push);
      toast('Earlier C'+block.original[i]+' · B'+row.id+' → '+titleOf(block));
      return;
    }
    const where=block.hosts.includes(h)?h:block.hosts.reduce((best,f)=>{
      const score=z=>z.routes.find(r=>r.id===block.id).n;
      return score(f)>score(best)?f:best;
    });
    choose(where,where.routes.find(r=>r.id===block.id),null,null,'assembly',push);
  }
  function home() {
    const [id,,code,chosen]=examples[0],f=db.hosts[code],r=f.routes.find(x=>x.id===id);
    const i=r.pos.findIndex(x=>chosen.every(g=>A.generators(r.block,x).includes(g)));
    choose(f,r,i,chosen,'assembly',false);
  }
  async function readAddress() {
    const hash=location.hash.slice(1);
    if(!hash)return home();
    try {
      if(/^PP\d+$/i.test(hash)){
        const target=await A.locate(+hash.slice(2),h);
        if(location.hash.slice(1)===hash)choose(target.host,target.route,target.i,target.chosen,'assembly',false);
        return;
      }
      const core=parseCore(hash);
      if(core?.explicit)return await openCore(core,false);
      const [code,id,index,step,gs]=hash.split('/');
      const host=db.hosts[code],key=id&&parseCore(id);
      const r=!id?defaultRoute(host):key?host.routes.find(t=>t.block===byNumber(key)):null;
      const i=index?Number(index)-1:optimal(r),state=step||'assembly';
      if(!['core','max','assembly'].includes(state)||!r.pos[i])throw new Error();
      const g=A.generators(r.block,r.pos[i]);
      const selected=gs==='all'?g.filter(Boolean):gs?.startsWith('g')?gs.slice(1).split('.').map(i=>g[parseInt(i,36)]):
        gs?gs.split('.').map(Number).filter(x=>x!==0):null;
      if(selected?.some(x=>!g.includes(x)))throw new Error();
      choose(host,r,i,selected,state,false);
    }catch(e){home();toast('Unknown selection. Opened the mixed example on M022.');}
  }
  function paint(reset=false,push=true) {
    const stamp=++version;
    const max=stage==='max',bare=stage==='core',use=currentChoice();
    const top=h.routes.find(t=>t.id===h.top[0]);
    const shownBlock=max?top.block:b;
    $('headline').textContent=max?nameOf(h):titleOf(b);
    $('tag').textContent=max?'Maximal fan':names[availableMode(b,p.cap)];
    $('detail').textContent=max?nHost(h):amount(route.n,'PP type')+' on '+h.code+(route.pos.length>1?' · '+route.pos.length+' placements':'');
    q($('assembly'),'h2').textContent=max?titleOf(b)+' generators':'Generators';
    const mask=max?top.pos[h.top[1]].cap:bare?0:use;
    const valid=max||!!mask||gens.includes(0);
    const shape=max?{base:h.active,extra:{},weights:top.pos[h.top[1]].weights}:p;
    view.kinds=max?[]:b.kinds;
    shape.kinds=view.kinds;
    activeModel=Geometry.make(h,shape,max?0:mask,valid);
    activeMask=mask;
    view.guides=$('guides').checked;
    view.omitted=$('omitted').checked;
    view.set(h,p,activeModel,stage,reset);
    const [v,e,f]=activeModel.stats;
    $('fanStats').textContent=v+' chambers · '+e+' walls · '+f+' nodes';
    $('ppStats').textContent=valid?v+' vertices · '+e+' edges · '+f+' faces':'Infeasible bare core';
    $('sphere').setAttribute('aria-label',nameOf(h)+' spherical fan, '+$('fanStats').textContent+'. Drag to rotate both figures.');
    $('solid').setAttribute('aria-label','Parquet polyhedron, '+$('ppStats').textContent+'. Drag to rotate both figures.');
    $('solid').hidden=!valid;$('obstruction').hidden=valid;
    if(!valid) {
      const must=gens.reduce((x,y)=>x&y,p.cap);
      $('why').textContent=must?'Every generator here requires '+(A.bits(must).length===1?'site '+A.bits(must)[0]:'sites '+A.bits(must).join(', '))+'.':'This core needs a nonempty generator to close with positive edge lengths.';
      $('firstOpen').textContent='Apply '+setName(gens[0]);
    }
    $('guideLabel').hidden=max||bare||!p.cap;
    $('omitLabel').hidden=max||activeModel.active.length===h.active.length;
    $('wallType').textContent=max?'Maximal walls':'Core walls';
    $('added').hidden=bare||max||!mask;
    for(const el of $('stages').children)el.setAttribute('aria-pressed',el.dataset.stage===stage);
    updateControls();
    $('atlas').hidden=true;$('atlas').removeAttribute('href');$('typeID').textContent=valid?'…':'No PP type';
    $('otherHosts').hidden=true;curId=null;compatible=[];
    document.title=nameOf(h)+' · '+(max?'Maximal fan':titleOf(b))+' | PFan Atlas';
    if(valid) {
      A.identify(shownBlock,mask).then(id=>{
        if(version!==stamp)return;
        curId=id;$('typeID').textContent='PP '+fmt(id);
        const ref=window.atlasLink(shownBlock,mask,id);
        $('atlas').href=ref.url;q($('atlas'),'span').textContent=ref.label;
        $('atlas').title='Open '+ref.label+' in the Parquet Atlas';$('atlas').hidden=false;
        compatible=shownBlock.hosts.filter(host=>host.routes.find(r=>r.id===shownBlock.id).pos.some(w=>A.fits(mask,w.cap)));
        $('otherHosts').hidden=compatible.length<2;
        $('otherHosts').textContent='Available on '+compatible.length+' fans';
      }).catch(warn);
    }
    remember(push);
  }
  function configureControls() {
    const select=$('unions'),place=$('placements');
    select.replaceChildren();
    const placeholder=new Option('Choose a union','');placeholder.disabled=true;select.add(placeholder);
    if(options)for(const m of options)select.add(new Option(m?setName(m):'∅  ·  Bare core',m));
    select.hidden=!options;
    $('editSites').hidden=!!options;
    $('unionLabel').htmlFor=options?'unions':'editSites';
    place.hidden=route.pos.length===1;place.replaceChildren();
    route.pos.forEach((pl,i)=>place.add(new Option('Placement '+(i+1)+' · '+amount(A.bits(pl.cap).length,'site'),i)));
    place.value=pos;
    $('genTools').hidden=gens.length<36;
    siteKey();buildGenerators();
  }
  function selectedGenerator(g){
    return stage==='assembly'&&(g?picked.has(g):!picked.size);
  }
  function buildGenerators(){
    const parent=$('gens');parent.replaceChildren();parent.scrollTop=0;
    const query=$('genQuery').value.trim(),req=query?query.split(/[,\s]+/).filter(Boolean).map(Number):[];
    const fragment=document.createDocumentFragment();
    for(const g of gens) {
      if(($('onlyPicked').checked&&!selectedGenerator(g))||req.some(i=>!A.bits(g).includes(i)))continue;
      const el=document.createElement('button');
      el.dataset.g=g;el.setAttribute('aria-label',g?'Generator '+setName(g):'Empty generator, bare core');
      el.title=g?siteList(g):'Use the bare core';
      el.onpointerenter=e=>{if(e.pointerType==='mouse')view.spotlight(g);};
      el.onpointerleave=()=>view.spotlight(0);
      el.onfocus=()=>{if(el.matches(':focus-visible'))view.spotlight(g);};
      el.onblur=()=>view.spotlight(0);
      el.onclick=()=>{
        if(stage!=='assembly'||!g)picked.clear();
        if(g) {if(picked.has(g))picked.delete(g);else picked.add(g);}
        stage=picked.size||gens.includes(0)?'assembly':'core';
        paint();
      };
      fragment.append(el);
    }
    if(!fragment.childNodes.length&&p.cap) {
      const p=document.createElement('span');p.className='meta';p.textContent='No matching generators.';fragment.append(p);
    }
    parent.append(fragment);refreshPressed();
  }
  function refreshPressed(){
    for(const el of $('gens').querySelectorAll('button')) {
      const g=+el.dataset.g,on=selectedGenerator(g);
      if(el.getAttribute('aria-pressed')===String(on))continue;
      el.setAttribute('aria-pressed',on);
      el.innerHTML=(on?icon('check'):'')+setName(g);
    }
  }
  function updateControls() {
    const use=currentChoice(),assembling=stage==='assembly';
    if($('onlyPicked').checked) {
      if(!assembling)$('onlyPicked').checked=false;
      buildGenerators();
    } else refreshPressed();
    $('selectedCount').textContent=!p.cap?'Bare core only':!assembling?amount(gens.length,'generator'):
      !picked.size?'Bare core':picked.size+' selected';
    $('browseChoices').hidden=!!p.cap;
    if(!p.cap) $('browseChoices').textContent=h.expandable?'Try '+titleOf(defaultRoute(h).block)+' with nonempty generators':'Browse fans with nonempty generators';
    $('clear').hidden=$('all').hidden=!p.cap;
    $('clear').disabled=!use&&(assembling||stage==='core');
    $('all').disabled=assembling&&gens.filter(Boolean).every(g=>picked.has(g));
    const title=featuredName(b.id);
    const word='active site';
    if(stage!=='assembly')$('onlyPicked').disabled=true;
    else $('onlyPicked').disabled=false;
    $('hint').textContent=!h.expandable?'Each core on '+h.code+' gives one type. ∅ leaves its walls unchanged.':
      !p.cap?'Only ∅ is available for this core on '+h.code+'. It leaves the walls unchanged.':
      stage!=='assembly'?'Choose a generator to start an assembly.':
      (gens.length>=36?amount(gens.length,'generator')+' · ':title?title+' · ':'')+amount(A.bits(use).length,word)+(options?' · '+amount(options.length,'admissible union'):' · '+amount(A.bits(p.cap).length,'available site'));
    $('unions').parentElement.hidden=!p.cap&&route.pos.length===1;
    $('unions').value=assembling?String(use):'';
    $('editSites').textContent=assembling?setName(use):'Enter sites';
    $('editSites').title='Enter the site numbers for an admissible union';
  }
  function useMask(m){
    const selected=A.represent(b,m);
    if(!selected||!A.fits(m,p.cap))throw new Error('These sites do not form an admissible union in this placement.');
    picked=new Set(selected);stage='assembly';
    $('genQuery').value='';$('onlyPicked').checked=false;buildGenerators();paint();
  }
  function clearFilters() {
    $('searchCore').value='';$('mode').value='';$('sort').value='recommended';
    $('onlyFree').checked=$('onlyBare').checked=false;
  }
  function coreFilters(){
    const term=$('searchCore').value.trim().toLowerCase(),by=$('sort').value;
    const narrow=$('mode').value,free=$('onlyFree').checked,bare=$('onlyBare').checked;
    const match=parseCore(term);
    const numbers=r=>match.key==='core'?[r.block.core]:r.block[match.key];
    $('filters').classList.toggle('applied',!!narrow||bare||by!=='recommended');
    const result=h.routes.filter(r=>{
      const t=r.block;
      if(free&&!r.pos.some(v=>v.cap)||bare&&!t.gen.includes(0))return false;
      const cap=A.union(r.pos.map(v=>v.cap));
      const kinds=siteGroups(t,cap);
      if(narrow&&(narrow.startsWith('site:')?!kinds.has(narrow.slice(5)):narrow!==modeOf(r)))return false;
      if(match)return numbers(r).some(n=>match.explicit?Number(n)===match.n:String(n).includes(match.n));
      return !term||(names[modeOf(r)]+' '+(featuredName(t.id)||'')+' '+titleOf(t)+' '+
        [...kinds.keys()].map(k=>siteTypes[k].slice(0,2).join(' ')).join(' ')).toLowerCase().includes(term);
    });
    const pref=featured.filter(k=>result.some(r=>r.id===k));
    const rank=r=>{const i=pref.indexOf(r.id);return i<0?100:i;};
    const sort={recommended:(x,y)=>rank(x)-rank(y),core:(x,y)=>x.block.core-y.block.core,types:(x,y)=>y.n-x.n,gen:(x,y)=>y.nGen-x.nGen,v:(x,y)=>x.block.stats[0]-y.block.stats[0]};
    const exact=r=>+numbers(r).some(n=>Number(n)===match.n);
    return result.sort((x,y)=>(match?exact(y)-exact(x):0)||sort[by](x,y)||sort.core(x,y));
  }
  const thumbs=new IntersectionObserver(entries=>{
    for(const {target,isIntersecting} of entries) if(isIntersecting&&target._thumb) {
      PPDraw.thumbnail(target,...target._thumb);thumbs.unobserve(target);
    }
  },{rootMargin:'160px'});
  function thumb(canvas,host,active){canvas._thumb=[host,active];thumbs.observe(canvas);}
  function resetThumbs(parent){for(const c of parent.querySelectorAll('canvas'))thumbs.unobserve(c);}
  function listCores(reveal=false){
    sideQuery=coreFilters();loaded=0;
    $('nCores').textContent=sideQuery.length===h.routes.length?fmt(sideQuery.length):fmt(sideQuery.length)+' of '+fmt(h.routes.length);
    resetThumbs(countList);countList.replaceChildren();countList.scrollTop=0;
    const index=sideQuery.indexOf(route);
    // Append only visible batches. A deep link pins a distant selection first.
    if(reveal&&index>=48)sideQuery.unshift(...sideQuery.splice(index,1));
    if(!sideQuery.length){
      countList.innerHTML='<div class="empty">No cores match these filters. <button class="textbtn">Clear filters</button></div>';
      q(countList,'button').onclick=()=>{clearFilters();listCores();};return;
    }
    appendCores();
    if(reveal&&index>=5&&index<48) {
      const sel=q(countList,'[aria-current=true]');
      if(sel)countList.scrollTop=Math.max(0,sel.getBoundingClientRect().top-countList.getBoundingClientRect().top-65);
    }
  }
  function appendCores(){
    q(countList,'.moreList')?.remove();
    const f=document.createDocumentFragment();
    for(const r of sideQuery.slice(loaded,loaded+48)) {
      const t=r.block,el=document.createElement('button');
      el.className='coreRow';el.dataset.id=r.id;el.setAttribute('aria-current',String(r===route));
      el.innerHTML='<canvas aria-hidden="true"></canvas><span class="cText"><strong>'+titleOf(t)+'</strong><small>'+amount(r.n,'PP type')+'</small></span><span class="tiny">'+names[modeOf(r)]+'</span>';
      el.title=titleOf(t)+' · '+amount(t.stats[0],'chamber')+' · '+amount(r.nGen,'generator');
      el.onclick=()=>choose(h,r,null,null,'assembly',true,false);
      thumb(el.firstChild,h,r.pos[0].base);f.append(el);loaded++;
    }
    countList.append(f);
    if(loaded<sideQuery.length) {
      const next=document.createElement('button');next.className='moreList';next.textContent='More cores';next.onclick=appendCores;countList.append(next);
    }
  }
  function markSelected(){for(const el of countList.querySelectorAll('.coreRow'))el.setAttribute('aria-current',String(+el.dataset.id===b.id));}
  function openSide() {
    $('sidebar').classList.add('open');$('shade').hidden=false; $('sideClose').focus();
    PPDraw.thumbnail($('hostIcon'),h,h.active);
    for(const c of countList.querySelectorAll('canvas'))thumbs.observe(c);
  }
  function closeSide(){$('sidebar').classList.remove('open');$('shade').hidden=true;}
  function fanList() {
    const raw=$('fanSearch').value.trim().toLowerCase().replace('h3','h₃').replace('b3','b₃');
    const term=/^m\d{1,3}$/.test(raw)?'m'+raw.slice(1).padStart(3,'0'):raw;
    const family=$('family').value,order=$('fanOrder').value;
    const choices=$('hasChoices').checked,ind=$('onlyInd').checked;
    const list=fanPool.filter(f=>(!ind||PPMaxima.ind.includes(+f.code.slice(1)))&&(!choices||f.expandable)&&(!family||f.category===family)&&(!term||(nameOf(f)+' '+catName(f.category)+' '+f.category+' '+f.source).toLowerCase().includes(term)));
    if(order!=='id')list.sort({variable:(a,b)=>b.expandable-a.expandable,cores:(a,b)=>b.routes.length-a.routes.length,types:(a,b)=>b.total-a.total,size:(a,b)=>b.stats[0]-a.stats[0]}[order]);
    $('fanN').textContent=otherMode?'PP '+fmt(curId)+' · '+amount(list.length,'compatible fan'):list.length===141?
      '141 maximal fans → '+amount(db.blocks.length-1,'core')+' → '+amount(db.total,'PP type'):fmt(list.length)+' of 141 fans';
    const parent=$('fanList');resetThumbs(parent);parent.replaceChildren();parent.scrollTop=0;
    for(const f of list) {
      const el=document.createElement('button');el.className='fanCard';el.dataset.host=f.code;
      el.setAttribute('aria-current',String(f===h));
      const expansion=f.expandable?amount(f.expandable,'expandable core'):'Only ∅ on this fan';
      el.innerHTML='<canvas aria-hidden="true"></canvas><span><strong>'+nameOf(f)+'</strong><small>'+f.stats[0]+' chambers · '+f.stats[1]+' walls</small><small>'+nHost(f)+'</small><small class="'+(f.expandable?'expandable':'')+'">'+expansion+'</small></span>';
      el.title=catName(f.category)+(f.words?' · '+f.words:'');
      el.onclick=()=>{
        $('fanDialog').close();
        if(otherMode){
          const shown=stage==='max'?h.top[0]:b.id;
          const r=f.routes.find(r=>r.id===shown),i=r.pos.findIndex(w=>A.fits(activeMask,w.cap));
          choose(f,r,i,A.represent(r.block,activeMask));
        }else if(f!==h)choose(f,null,null,null,'max');else closeSide();
      };
      if(otherMode)parent.append(el);
      else{
        const entry=document.createElement('div');entry.className='fanEntry';
        entry.append(el,browseMaxima.familyLink(+f.code.slice(1)));parent.append(entry);
      }
      thumb(el.firstChild,f,f.active);
    }
    if(!list.length)parent.innerHTML='<p class="empty">No matching fans. Try another fan number or clear a filter.</p>';
  }
  function openFans(compatibleOnly=false,choices=false) {
    otherMode=compatibleOnly;fanPool=otherMode?compatible:Object.values(db.hosts);
    $('onlyInd').checked=false;
    $('fanOptions').hidden=otherMode;
    $('hasChoices').checked=choices;
    $('choiceCount').textContent=amount(fanPool.filter(f=>f.expandable).length,'fan');
    $('fanTitle').textContent=otherMode?'Other placements of this type':'Maximal fans';
    $('family').replaceChildren(new Option('All facet profiles',''));
    for(const s of new Set(fanPool.map(f=>f.category)))$('family').add(new Option(catName(s),s));
    $('fanSearch').value='';$('fanOrder').value=choices?'variable':'id';$('fanDialog').showModal();browseMaxima.open(compatibleOnly,choices);
    if(innerWidth>700)$('fanSearch').focus();
  }
  function dialog(id) {
    const d=$(id);d.showModal();
    const input=q(d,'input');if(input){input.focus();input.select();}
    if(q(d,'.error'))q(d,'.error').textContent='';
  }
  function enlarge(open){
    $('scene').classList.toggle('large',open);
    $('expand').setAttribute('aria-pressed',open);
    $('expand').title=open?'Exit enlarged view':'Enlarge both views';
    $('expand').setAttribute('aria-label',$('expand').title);
  }
  function themeIcon(){
    const night=document.documentElement.dataset.theme==='dark';
    $('theme').innerHTML=icon(night?'sun':'moon');$('theme').title=night?'Light theme':'Dark theme';
  }
  function selectNumbering(){
    const family=+$('numbering').value,cells=window.PPLinks.cells[family-1],select=$('atlasCell');
    $('cellLabel').hidden=!cells;
    select.replaceChildren(new Option('Family-wide number',''));
    if(!cells)return;
    const belts={seam:'Partial seam',rectangles0:'Aligned rectangles',rectangles1:'Staggered rectangles',trapezoids1:'Alternating trapezoids',antiprism:'Decagonal antiprism'};
    for(const [key,,size] of cells){
      const [a,b]=key.split('-');
      const label=key==='bare'?'Bare dodecahedron':family===1?amount(+a,'modified center')+' · '+amount(+b,'seat'):belts[a]+' · '+amount(+b,'restored pole');
      select.add(new Option(label+' ('+fmt(size)+')',key));
    }
  }
  async function findType(input){
    const text=input.trim().replace(/^PP\s*#\s*/i,'PP ');
    if(text.includes('#')||/^https?:\/\//i.test(text)){
      const {family,ordinal}=window.atlasParseURL(text);
      return window.atlasLookup(db,family,ordinal);
    }
    const ref=text.replace(/[,\s]/g,'').match(/^(?:atlas)?(\d+)\.(\d+)$/i);
    if(ref) return window.atlasLookup(db,+ref[1],+ref[2]);
    const m=text.match(/^(PP|type)?\s*(\d{1,3}(?:[,\s]\d{3})+|\d+)$/i);
    if(!m)throw new Error('Enter a PP number, an Atlas reference such as 11.1, or a link to a type.');
    const n=Number(m[2].replace(/[,\s]/g,'')),family=+$('numbering').value;
    if(!family||m[1]?.toUpperCase()==='PP')return n;
    const cell=window.PPLinks.cells[family-1]?.find(c=>c[0]===$('atlasCell').value);
    if(cell&&(n<1||n>cell[2]))throw new Error('For this cell, enter a type from 1 to '+fmt(cell[2])+'.');
    return window.atlasLookup(db,family,cell?cell[1]+n-1:n);
  }
  async function init(){
    for(const block of db.blocks.slice(1)){
      for(const n of block.original)oldCores.set(+n,block);
      for(const n of block.legacy)oldBlocks.set(+n,block);
    }
    view=new PPDraw.Viewer($('sphere'),$('solid'),visibleText);
    $('workspace').hidden=false;$('startup').hidden=true;
    themeIcon();
    $('theme').onclick=()=>{
      const t=document.documentElement.dataset.theme==='dark'?'light':'dark';
      document.documentElement.dataset.theme=t;
      try {localStorage.setItem('parquet-fans-theme',t);} catch {}
      themeIcon();view.schedule();PPDraw.thumbnail($('hostIcon'),h,h.active);
      countList.querySelectorAll('canvas').forEach(c=>thumbs.observe(c));
    };
    browseMaxima=MaximaBrowser(db.hosts,fanList,f=>{
      $('fanDialog').close();
      if(f===h)choose(h,route,pos,[...picked],'max');
      else choose(f,null,null,null,'max');
    });
    $('browse').onclick=$('mHost').onclick=$('host').onclick=()=>openFans();
    $('otherHosts').onclick=()=>openFans(true);
    $('mCore').onclick=openSide;$('sideClose').onclick=$('shade').onclick=closeSide;
    $('onlyInd').onchange=$('family').onchange=$('fanOrder').onchange=$('hasChoices').onchange=fanList;
    $('browseChoices').onclick=()=>h.expandable?choose(h,defaultRoute(h)):openFans(false,true);
    for(const el of document.querySelectorAll('[data-close]'))el.onclick=()=>el.closest('dialog').close();
    for(const el of document.querySelectorAll('dialog'))el.onclick=e=>{
      const r=el.getBoundingClientRect();
      if(e.target===el&&(e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom))el.close();
    };
    $('searchCore').oninput=()=>listCores();
    $('searchCore').onkeydown=e=>{if(e.key==='Enter'&&sideQuery.length)choose(h,sideQuery[0]);};
    $('filters').onclick=()=>{$('filterOptions').hidden=!$('filterOptions').hidden;$('filters').setAttribute('aria-expanded',!$('filterOptions').hidden);};
    $('mode').onchange=$('sort').onchange=$('onlyFree').onchange=$('onlyBare').onchange=()=>listCores();
    $('unfilter').onclick=()=>{clearFilters();listCores();};
    countList.onscroll=()=>{if(loaded<sideQuery.length&&countList.scrollTop+countList.clientHeight>countList.scrollHeight-130)appendCores();};
    for(const el of $('stages').children)el.onclick=()=>{
      stage=el.dataset.stage;
      if(stage==='assembly'&&!picked.size&&!gens.includes(0))picked.add(gens[0]);
      paint();
    };
    $('guides').onchange=$('omitted').onchange=()=>{
      view.guides=$('guides').checked;view.omitted=$('omitted').checked;view.schedule();
    };
    $('reset').onclick=()=>view.reset();$('flip').onclick=()=>view.turn(Math.PI,0);
    $('plus').onclick=()=>view.zoomBy(.2);$('minus').onclick=()=>view.zoomBy(-.2);
    $('expand').onclick=()=>enlarge(!$('scene').classList.contains('large'));
    $('genQuery').oninput=$('onlyPicked').onchange=buildGenerators;
    $('firstOpen').onclick=()=>useMask(gens[0]);
    $('placements').onchange=()=>choose(h,route,+$('placements').value,null,'assembly',true,false);
    $('unions').onchange=()=>useMask(+$('unions').value);
    $('all').onclick=()=>{picked=new Set(gens.filter(Boolean));stage='assembly';$('onlyPicked').checked=false;$('genQuery').value='';buildGenerators();paint();};
    $('clear').onclick=()=>{picked.clear();stage=gens.includes(0)?'assembly':'core';$('onlyPicked').checked=false;$('genQuery').value='';buildGenerators();paint();};
    window.atlasFamilies.forEach((name,i)=>{
      if(i)$('numbering').add(new Option('Atlas '+i+' · '+name,i));
    });
    $('numbering').onchange=selectNumbering;
    $('find').onclick=()=>dialog('jump');
    $('jumpForm').onsubmit=async e=>{
      e.preventDefault();const err=q(e.currentTarget,'.error');
      try{
        const ref=parseCore($('ppInput').value);
        if(ref?.explicit){
          await openCore(ref,true);$('jump').close();return;
        }
        const id=await findType($('ppInput').value);
        const x=await A.locate(id,h);
        $('jump').close();choose(x.host,x.route,x.i,x.chosen);
      }catch(e){err.textContent=e.message;}
    };
    $('editSites').onclick=()=>{
      $('siteNote').textContent='Available sites are '+setName(p.cap)+'. Enter a union of generators separated by commas.';
      $('siteInput').value=A.bits(currentChoice()).join(', ');dialog('custom');
    };
    $('siteForm').onsubmit=e=>{
      e.preventDefault();const value=$('siteInput').value.replace(/[{}∅]/g,'').trim();
      try{
        const ids=value?value.split(/[,\s]+/):[];
        if(ids.some(x=>!/^\d+$/.test(x)||+x>=b.kinds.length||!(p.cap&(1<<+x))))throw new Error('Use only the site numbers listed above.');
        useMask(A.union(ids.map(i=>1<<i)));$('custom').close();
      }catch(e){q($('siteForm'),'.error').textContent=e.message;}
    };
    buildExamples();
    $('siteDetails').onclick=showDetails;
    operationBrowser();
    const fans=Object.values(db.hosts);
    $('fanSummary').textContent=amount(fans.filter(t=>t.expandable).length,'fan')+' have at least one nonempty generator. On '+
      fmt(fans.filter(f=>f.routes.some(r=>r.pos.some(x=>A.generators(r.block,x).filter(Boolean).length>=2))).length)+' fans at least two nonempty generators occur in the same placement.';
    $('guide').onclick=()=>dialog('help');
    $('share').onclick=async()=>{
      const url=location.href.split('#')[0]+address();
      try{await navigator.clipboard.writeText(url);toast('Selection link copied');}
      catch {window.prompt('Copy selection link',url);}
    };
    addEventListener('keydown',e=>{
      if(document.querySelector('dialog[open]'))return;
      if(e.key==='Escape'){closeSide();enlarge(false);}
      if(e.key==='/'&&e.target.tagName!=='INPUT'){e.preventDefault();dialog('jump');}
    });
    addEventListener('hashchange',()=>{if(location.hash!==address())readAddress();});
    addEventListener('resize',()=>{if(innerWidth>940)closeSide();PPDraw.thumbnail($('hostIcon'),h,h.active);});
    const browse=new URLSearchParams(location.search).has('browse')&&!location.hash;
    await readAddress();
    if(browse)openFans();
  }
  Assembly.load().then(data=>{db=data;return init();}).catch(e=>{
    $('startup').hidden=false;$('startup').textContent='Cannot open the catalogue. '+e.message;console.error(e);
  });
})();
