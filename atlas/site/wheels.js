(()=>{
  'use strict';
  const {$,num,plur,icon,announce,field,chooser,modal,setNumber,bindNavigation}=AtlasUI;
  const {templates,cores,types,count,available,bits,nearest,labelled,rules,diamonds,one,paths,triangles}=Wheels;
  const patterns=triangles||paths, forms=one||patterns, hasGraph=forms||diamonds;
  const maps=triangles?TriangleMap:paths?PathMap:one?OneMap:diamonds?DiamondMap:WheelMap;
  const {colors,category,anatomy,graph,svg,render}=maps;
  const total=types.length-1;
  const saved=new Map();
  // Restrict menus and possible edits to the surviving types. Keep ordinal,
  // symmetry and geometry indices intact, including all equivalent labels.
  if(FaceFilter.active)for(const t of templates){
    t.geometryCount=t.cores.length;
    for(const c of t.cores){
      c.originalBlocks=c.blocks;
      c.blocks=new Map();
      c.matchCount=0;
      for(const [r,block] of c.originalBlocks){
        const list=block.filter(FaceFilter.ok);
        if(list.length)c.blocks.set(r,list);
        c.matchCount+=list.length;
      }
      c.first=c.blocks.values().next().value?.[0];
    }
    t.cores=t.cores.filter(c=>c.matchCount);
    t.size=t.cores.reduce((n,c)=>n+c.matchCount,0);
    t.first=t.cores[0]?.first;
    for(const p of t.placements.values())p.options=p.options.filter(s=>FaceFilter.ok(s.n));
  }
  const visible=templates.filter(t=>t.size);
  let state, solid, data, requested, mode='model';
  const family=t=>triangles?'Triangles and their extensions':paths?'Paths and disjoint paths':one?'One diamond and its extensions':diamonds?'Two disjoint diamonds':t.number===65?'Extended wheel':'Pentagonal wheel';
  const folder=triangles?'triangles':paths?'paths':one?'one':diamonds?'diamonds':'wheels';
  const mapName=forms?'Form':'Template';
  const tipText=(t,m)=>bits([...t.labels],m).join(' ')||'None';
  const names=(t,m)=>bits(t.names,m).join(', ')||'None';
  const shape=(t,tips)=>t.placements.get(tips);
  const typeCount=n=>num(n)+(n===1?' type':' types');
  function read() {
    const {t,tips,open,n,c,r}=state;
    return {t,tips,open,n,c,r,block:c.blocks.get(r),slots:available(t,tips),limits:rules(state)};
  }
  function showSide(){
    render($('mini'),$('miniHint'),state,hasGraph?mode!=='contacts':mode==='map',edit);
    render($('paired'),$('pairedHint'),state,hasGraph,edit);
  }
  const centerFace=()=>solid.faces.find(f=>f.templateFace===state.t.center);
  const centerShape=()=>({3:'triangle',4:'quadrilateral',5:'pentagon',6:'hexagon'})[centerFace().v.length];
  if(triangles)$('legend').onclick=e=>{
    if(e.target.closest('#inspectCenter'))View.inspect(centerFace());
  };
  function viewContact(s){
    const {t}=s;
    return {
      node:i=>t.labels[i],edge:i=>t.names[i],tipColor:colors.Tip,tipStroke:'#93324d',
      describe:f=>hasGraph?maps.origin(t,f):(f.node==null?'':(f.node===0?'Hub ':'')+t.labels[f.node]+' · ')+'Template face '+f.templateFace,
      draw:()=>render($('graph'),$('mapHint'),s,mode==='contacts',edit),
      legend:(_,isMap,palette,swatch)=>{
        const graphMode=mode==='contacts';
        const list=isMap?t.faces.map(([,w],i)=>{
          const node=t.nodes.indexOf(i);
          if(node<0&&graphMode||node>=0&&(s.tips>>node&1))return null;
          return category(w,node,t,i);
        }):
          solid.faces.map(f=>category(f.angles,f.node,t,f.templateFace));
        const items=Object.keys(colors).filter(k=>list.includes(k)).map(k=>{
          if(triangles&&!isMap&&k==='Central face'){
            const label='Central '+centerShape();
            return '<button id="inspectCenter" title="Inspect the central face" aria-haspopup="dialog">'+swatch(label,colors[k])+'</button>';
          }
          return swatch(k,colors[k]);
        });
        if(s.tips)items.push(swatch('Restored tip',colors.Tip,'tip'));
        if(isMap && (available(t,s.tips)&~s.open))items.push(swatch('Closed',graphMode?'#557993':'white',graphMode?'line':'tip'));
        if(s.open)items.push(swatch('Open','#f38a24','line'));
        return items.join('');
      }
    };
  }
  function switchView(to){
    mode=to;
    View.switchTo(to==='map'||to==='contacts',to==='tiles');
    $('map').setAttribute('aria-pressed',mode==='map');
    $('contacts').setAttribute('aria-pressed',mode==='contacts');
    showSide();
  }
  function present(s){
    const {t,c,n,tips,open,r}=s;
    const resetView=state?.t!==t;
    state=s;
    data=saved.get(t.number);
    solid=Wheels.mesh(s,data);
    for(const f of solid.faces)f.color=colors[category(f.angles,f.node,t,f.templateFace)];
    solid.viewDirection=one?[.19,-1,.2]:diamonds?[.35,-1,.49]:t.number===65?[-1.6,-.52,1]:[0,-.37,1];
    solid.viewTilt=!hasGraph&&t.number===65?1.25:0;
    let step=0;
    const opened=solid.opened.map(e=>e.site).sort((a,b)=>a-b);
    $('findEdge').hidden=!r;
    if(r) {
      $('findEdge').title='Find '+t.names[opened[0]];
      $('findEdge').onclick=()=>{
        View.focusOpening(opened[step]);
        announce('Open contact '+t.names[opened[step]]);
        step=(step+1)%r;
        $('findEdge').title='Find '+t.names[opened[step]];
      };
    }
    const suffix=s===types[n]?'':'-'+tips+'-'+open;
    const hash='#type-'+n+suffix;
    if(location.hash!==hash)history.replaceState(null,'',hash);
    if(hasGraph)maps.summary(t);
    else for(const id of ['basic','extended']) $(id).setAttribute('aria-pressed',(id==='extended')===(t.number===65));
    const v=solid.vertices.length,f=solid.faces.length;
    $('stats').innerHTML=[[v,'vertices'],[v+f-2,'edges'],[f,'faces']].map(([q,l])=>'<span><strong>'+q+'</strong> '+l+'</span>').join('');
    $('solid').setAttribute('aria-label',family(t)+', '+mapName.toLowerCase()+' '+t.number+', '+plur(count(tips),'restored tip')+', '+plur(r,'opening')+', type '+num(n));
    $('prev').disabled=n===1;
    $('next').disabled=n===total;
    $('type-input').innerHTML='<label class="count-input">Type <input aria-label="Type number"> of '+num(total)+'</label>';
    setNumber($('type-input').querySelector('input'),n,total,x=>choose(types[x]));
    $('status').hidden=true;
    controls();
    showSide();
    View.show({contactMap:viewContact(s),closeOpening:site=>edit(null,site)},solid);
    if(patterns)solid.viewDirection=maps.direction(solid);
    if(resetView)View.reset();
    FaceFilter.pager();
  }
  async function choose(s){
    if(!s||!FaceFilter.allow(s.n))return;
    const first=!state;
    requested=s;
    const no=s.t.number;
    if(!saved.has(no)){
      $('loading').textContent='Loading '+mapName.toLowerCase()+' '+no+'…';
      $('loading').hidden=false;
      try{
        const res=await fetch(folder+'/'+no+'.json');
        if(!res.ok)throw Error('Load failed');
        const d=await res.json();
        if(d.length!==(s.t.geometryCount??s.t.cores.length))throw Error('Incomplete geometry');
        saved.set(no,d);
      }catch{
        if(requested!==s)return;
        $('loading').innerHTML='The model could not load. <button class="bordered">Retry</button>';
        $('loading').querySelector('button').onclick=()=>choose(s);
        return;
      }
    }
    if(requested!==s)return;
    $('loading').hidden=true;
    present(s);
    if(!first && matchMedia('(max-width:900px)').matches && $('stage').getBoundingClientRect().top<0){
      $('workspace').scrollIntoView({block:'nearest'});
    }
  }
  function forTips(n){
    const {t,tips}=state;
    const base=types[n];
    if(n===state.n)return state;
    const open=Wheels.move(base.open,shape(t,tips).g.e);
    return labelled(n,tips,open);
  }
  function pick(parent,title,summary,onPick){
    const button=document.createElement('button');
    button.className='pick';
    button.setAttribute('aria-haspopup','dialog');
    button.title=title;
    button.setAttribute('aria-label',title+', '+summary);
    button.innerHTML='<span>'+summary+'</span>'+icon('gallery');
    button.onclick=onPick;
    parent.append(button);
  }
  function controls(){
    const {t,tips,c,r,n,block,limits,slots}=read();
    $('selectors').replaceChildren();
    if(forms){
      const list=maps.forms(t),row=field('','Form');
      chooser(row,'Form number',list.map(q=>({value:q.number,title:q.number})),t.number,
        value=>choose(types[templates[+value-1].first]),true);
      pick(row,'Browse forms',plur(t.cores.length,'core')+' · '+typeCount(t.size),templateGallery);
      $('tipRules').onclick=()=>maps.tipRules(state);
    }else if(!diamonds)pick(field('','Template'),'Browse templates',t.number+' · '+t.faces.length+' faces · '+typeCount(t.size),templateGallery);
    const a=field('','Restored tips');
    const options=Array.from(new Set(t.cores.map(d=>count(d.tips))));
    chooser(a,'Number of restored tips',options.map(value=>({value,title:value})),count(tips),
      k=>choose(types[t.cores.find(d=>count(d.tips)===+k).first]),true);
    pick(a,'Browse tip patterns',tipText(t,tips),()=>coreGallery(false));
    const b=field('','Open contacts');
    chooser(b,'Number of open contacts',[...c.blocks.keys()].map(value=>({value,title:value})),r,
      k=>choose(forTips(c.blocks.get(+k)[0])),true);
    pick(b,'Browse opening patterns',(block.indexOf(n)+1)+' of '+block.length,openingGallery);
    $('core').innerHTML=icon('gallery')+'Core '+c.number+' · '+typeCount(c.matchCount??c.masks.length);
    $('core').title='Browse all tip patterns for this '+mapName.toLowerCase();
    $('rules').textContent=!slots?'No contacts':limits.positive.length+limits.pairs.length?'Opening rules':'Free openings';
    $('rules').title=slots?'Show '+plur(count(slots),patterns?'surviving contact':'available contact')+' and the opening rules':'Why there are no contacts to open';
  }
  function gallery(title,lead,items,active,renderCard,select,kind){
    const pageSize=20, paged=items.length>(paths&&kind==='forms'?pageSize:65);
    modal(title,'<p>'+lead+'</p><div id="pages"></div><div id="grid" class="'+kind+'"></div>');
    $('dialog').dataset.mode='gallery';
    function fillGrid(start){
    const grid=$('grid');
    grid.replaceChildren();
    const fragment=document.createDocumentFragment();
    let current;
    for(const [i,item] of items.entries()){
      if(paged&&(i<start||i>=start+pageSize))continue;
      const b=document.createElement('button');
      b.innerHTML=renderCard(item,i);
      b.setAttribute('aria-pressed',item===active);
      b.onclick=()=>{$('dialog').close();select(item);};
      if(item===active)current=b;
      fragment.append(b);
    }
    grid.append(fragment);
    if(current && current.offsetTop>0){
      const d=$('dialog');
      if(current.offsetTop+current.offsetHeight>d.clientHeight)d.scrollTop=current.offsetTop-d.clientHeight*.38;
      current.focus({preventScroll:true});
    }
    }
    if(paged){
      const page=pageSize*Math.floor(items.indexOf(active)/pageSize);
      const options=Array.from({length:Math.ceil(items.length/pageSize)},(_,j)=>{
        const value=pageSize*j;
        if(paths&&kind==='forms')return {value,title:'Forms '+items[value].number+'–'+items[Math.min(value+pageSize,items.length)-1].number};
        return {value,title:'Patterns '+(value+1)+'–'+Math.min(value+pageSize,items.length)+' of '+items.length};
      });
      chooser($('pages'),paths&&kind==='forms'?'Form range':'Pattern range',options,page,x=>fillGrid(+x));
      fillGrid(page);
    }else fillGrid(0);
  }
  function templateGallery(){
    if(triangles){
      return gallery(FaceFilter.active?plur(visible.length,'matching form'):'All 10 forms',
        'Green marks A, B and C around the blue triangle. Gold marks the extensions. Ringed pentagons can turn into tips. Select a drawing to explore its types.',
        visible,state.t,q=>maps.card(q)+'<strong>Form '+q.number+'</strong><span>'+maps.shapeName(q)+'</span><span>'+
          plur(q.cores.length,'core')+' · '+typeCount(q.size)+'</span>',
        q=>choose(q===state.t?state:types[q.first]),'forms');
    }
    if(forms){
      const t=state.t,list=maps.forms(t);
      return gallery(maps.shapeName(t)+' · '+plur(list.length,'form'),
        paths?'Green marks the first path and gold a separate edge. A white ring marks an optional tip. Coral marks a required tip. Each form includes all its tip and opening patterns.':
        'The diamond is green. Three gold faces meet D. A white ring marks an optional tip and coral marks a required tip. Each count includes all tip and opening patterns.',
        list,t,q=>maps.card(q)+'<strong>Form '+q.number+'</strong><span>'+
        plur(q.cores.length,'core')+' · '+typeCount(q.size)+'</span>'+(paths?'<span>Template '+q.template+'</span>':''),q=>choose(q===t?state:types[q.first]),'forms');
    }
    gallery(plur(visible.length,'wheel template'),'Templates 1–64 have ten contacts. Template 65 has twelve. Each drawing includes the exterior face.',
      visible,state.t,t=>svg(anatomy(t))+'<strong>'+t.number+' · '+(t.number===65?'Extended':t.faces.length+' faces')+'</strong><span>'+
        plur(t.cores.length,'core')+' · '+typeCount(t.size)+'</span>',t=>choose(t===state.t?state:types[t.first]),'templates');
  }
  function coreGallery(all){
    const {t,tips,c}=state, k=count(tips);
    const list=t.cores.filter(d=>all||count(d.tips)===k);
    gallery(mapName+' '+t.number+' · '+(all?'All tip patterns':plur(k,'restored tip')),
        (forms?maps.tipSummary(t)+' ':'')+'Coral marks a restored tip. Each placement gives one core. The count below it includes all opening patterns that meet your face conditions.',
        list,c,d=>svg(graph(t,d===c?tips:d.tips))+'<strong>'+tipText(t,d===c?tips:d.tips)+'</strong><span>Core '+d.number+' · '+typeCount(d.matchCount??d.masks.length)+'</span>',
        d=>choose(c===d?state:types[d.first]),'placements');
  }
  function openingGallery(){
    const {t,tips,r,block,n,c,slots,limits}=read();
    gallery('Core '+c.number+' · '+plur(r,'open contact'),
      (r?'Orange lines show open contacts.':!slots?'There are no contacts to open.':'All surviving contacts are closed.')+
      (count(slots)<t.edges.length?' Dashed lines touch a restored tip and cannot open.':'')+
      (triangles&&maps.condition(t,limits)?' '+maps.condition(t,limits):
        paths&&maps.closed(limits)?' Padlocks mark contacts that must stay closed.':paths&&limits.positive.length?' A padlock marks a contact that must stay open.':''),
      block,n,(q,i)=>svg(graph(t,tips,forTips(q).open))+'<strong>Pattern '+(i+1)+'</strong><span>Type '+num(q)+'</span>'+
        (forms?'<span class="edgeList">'+(r?names(t,forTips(q).open):slots?'All closed':'No contacts')+'</span>':diamonds?'<small>'+(r?'Open '+names(t,forTips(q).open):slots?'All closed':'No contacts')+'</small>':''),
      q=>choose(forTips(q)),'placements');
  }

  function ruleText(t,limits,trial){
    if(triangles&&limits.pairs.length)return '<p>'+maps.condition(t,limits)+'</p>';
    const {positive,pairs}=limits;
    const unmet=m=>trial==null||!(trial&m);
    const rows=positive.filter(unmet).map(m=>count(m)===1?'<b>'+names(t,m)+'</b> must stay open.':'Open at least one of <b>'+names(t,m)+'</b>.');
    for(const [a,b] of pairs) if(trial==null||unmet(a)!==unmet(b)){
      if(!a||!b)rows.push('<b>'+names(t,a|b)+'</b> must stay closed.');
      else if(count(a)===1&&count(b)===1)rows.push('<b>'+names(t,a)+'</b> and <b>'+names(t,b)+'</b> must open or close together.');
      else if(hasGraph&&trial!=null){
        const active=trial&(unmet(a)?b:a),other=unmet(a)?a:b;
        rows.push('With <b>'+names(t,active)+'</b> open, at least one of <b>'+names(t,other)+'</b> must also be open.');
      }else rows.push('Open at least one in each group or none in either group.<br><b>'+names(t,a)+'</b> and <b>'+names(t,b)+'</b>');
    }
    if(hasGraph&&rows.length===1)return '<p>'+rows[0]+'</p>';
    return rows.length?'<ul>'+rows.map(v=>'<li>'+v+'</li>').join('')+'</ul>':'';
  }
  function explain(){
    const {t,open,c,slots,limits}=read();
    if(hasGraph)return maps.explain(state,limits,slots);
    const intro=!slots?'Every wheel contact touches at least one restored tip. This core gives a single type.':
      !limits.positive.length&&!limits.pairs.length?'Every subset of the '+plur(count(slots),'contact')+' can open.':
      'To close all the faces with positive edge lengths, the openings must satisfy all of these conditions.';
    modal('Opening rules · Core '+c.number,'<p>'+intro+'</p>'+ruleText(t,limits)+
      '<h3>Available contacts</h3><p>'+names(t,slots)+'</p><h3>Open now</h3><p>'+names(t,open)+'</p>');
  }
  function edit(node,site){
    const {t,tips,open,limits}=read(), before=state;
    const choices=hasGraph?new Map():null;
    let next=nearest(state,node,site,choices);
    const changeTip=i=>(tips>>i&1?'Bring back '+(t.labels[i]==='Q'?'square ':'pentagon '):'Restore tip ')+t.labels[i];
    const changeEdge=i=>(open>>i&1?'Close ':'Open ')+t.names[i];
    const action=node==null?changeEdge(site):changeTip(node);
    if(!next){
      if(FaceFilter.active){
        // Distinguish a filtered edit from an intrinsically forbidden one.
        for(const option of t.lookup.values()){
          const possible=node==null?option.tips===tips&&((option.open^open)>>site&1):(option.tips^tips)>>node&1;
          if(possible)return announce('This change is excluded by the face filter.');
        }
      }
      if(patterns&&site!=null)return explain();
      modal(action+'?',ruleText(t,limits,open^(1<<site))+'<p>'+(open>>site&1?'Closing':'Opening')+' it would require a different tip pattern or form.</p>');
      return;
    }
    function changes(to){
      const more=[];
      t.nodes.forEach((_,i)=>{if(i!==node&&((tips^to.tips)>>i&1))more.push(changeTip(i));});
      t.edges.forEach((_,i)=>{if(i!==site&&((open^to.open)>>i&1))
        more.push(available(t,to.tips)>>i&1?changeEdge(i):'Remove opening '+t.names[i]);});
      return more;
    }
    const more=changes(next);
    const apply=()=>{
      choose(next);
      announce('Type '+num(next.n)+' · '+plur(next.r,'open contact'),()=>choose(before));
    };
    if(!more.length)return apply();
    const review=choices?.size>1?
      '<p>Choose a result. '+(forms?'These options preserve as many other tips as possible, then change the fewest contacts.':'These options change the fewest other contacts.')+'</p><div class="outcomes">'+
      [...choices.values()].map((s,i)=>'<label><input type="radio" name="result" value="'+s.n+'"'+(i?'':' checked')+'>'+
        svg(graph(t,s.tips,s.open))+'<span><strong>'+changes(s).join('<br>')+'</strong><br>Type '+num(s.n)+'</span></label>').join('')+'</div>':
      '<p>'+ (hasGraph?'Additional '+(more.length===1?'change':'changes')+' for Type '+num(next.n):'This choice also requires the following changes.')+
        '</p><div class="extra-change">'+more.join('<br>')+'</div>';
    modal(action+'?',(node==null?ruleText(t,limits,open^(1<<site)):forms?'<p>'+maps.tipSummary(t)+'</p>':'')+review+
      '<div class="close-actions"><button class="bordered" id="cancelChange">Cancel</button><button id="applyClosure">Apply changes</button></div>');
    for(const radio of $('content').querySelectorAll('input[name="result"]'))radio.onchange=()=>{next=choices.get(+radio.value);};
    $('cancelChange').onclick=()=>$('dialog').close();
    $('applyClosure').onclick=()=>{$('dialog').close();apply();};
  }
  function details(){
    const {t,tips,c,n,open,r,block,slots,limits}=read(), {idx}=state;
    const group=data[c.index], [uid,pass]=group.info[idx];
    const original=c.originalBlocks?.get(r)??block;
    const fields=[
      ['Family',family(t)],...(diamonds?[['Join',DiamondMap.joinTitle(t)]]:[]),
      ...(forms?[['Contact graph',maps.shapeName(t)]]:[]),
      ...(forms&&!triangles?[['Template',t.template+(paths?' of 202':' of 74')]]:[]),
      ...(triangles?[['Central face','Form face '+t.center+' · '+centerShape()]]:[]),
      [mapName,t.number+' of '+templates.length+' · '+t.faces.length+' faces'],
      ['Core',c.number+' of '+cores.length],['Restored tips',tipText(t,tips)],[patterns?'Surviving contacts':'Available contacts',names(t,slots)],
      ...(patterns?maps.restrictions(t,limits):[]),
      ['Open contacts',r+' of '+count(slots)],['Open edges',names(t,open)],['Pattern',(original.indexOf(n)+1)+' of '+original.length],
      ...(original.length===block.length?[]:[['Matching pattern',(block.indexOf(n)+1)+' of '+block.length]]),
      ['First census pass',pass],['Map ID',uid]];
    const table=(title,head,rows)=>'<details><summary>'+title+' ('+rows.length+')</summary><table><thead><tr><th>ID</th>'+
      head.map(h=>'<th>'+h+'</th>').join('')+'</tr></thead><tbody>'+rows.map((row,i)=>'<tr><td>'+i+'</td>'+
      row.map(v=>'<td>'+v+'</td>').join('')+'</tr>').join('')+'</tbody></table></details>';
    modal('Type '+num(n)+' of '+num(total),'<dl class="props">'+fields.map(([k,v])=>'<dt>'+k+'</dt><dd>'+v+'</dd>').join('')+'</dl>'+
      '<h3>Displayed realization</h3><p>Coordinates are centred at the mean of the vertices. Face cycles run outwards. The label <i>k</i> denotes an angle of 180° − 360°/<i>k</i>.</p>'+
      table('Vertex coordinates',['x','y','z'],solid.vertices.map(p=>p.map(x=>+x.toFixed(6))))+
      table('Face cycles',['Vertices','Angle labels',...(hasGraph?[mapName+' face']:[])],solid.faces.map(f=>[f.v.join(' '),f.angles.join(' '),...(hasGraph?[f.templateFace+(f.node==null?'':' · '+t.labels[f.node])]:[])]))+
      table(mapName+' faces',['Vertices','Angle labels'],t.faces.map(([v,w],i)=>[v.join(' ')+(i===t.outer?' (exterior)':''),w.join(' ')]))+
      '<button class="bordered" id="download">'+icon('download')+'Download JSON</button>');
    $('download').onclick=()=>{
      const groupNames=m=>bits(t.names,m);
      const record={family:family(t),familyNumber:n,mapId:uid,firstPass:pass,coreNumber:c.number,coreId:group.id,
        ...(diamonds?{join:t.word}:{}),...(forms?{shape:t.shape,contactGraph:maps.shapeName(t),formNumber:t.number,formId:t.id,
          templateNumber:t.template,templateId:t.template_id,maximalTipSets:t.maximal,fullSetRequired:t.full_only,
          alternatingGroups:limits.alternating?.map(groupNames)}:{templateNumber:t.number,templateId:t.id}),
        [forms?'form':'template']:{faces:t.faces.map(([v,angles])=>({v,angles})),outerFace:t.outer,centralFace:t.center,
          labelledFaces:Object.fromEntries(t.nodes.map((v,i)=>[t.labels[i],v])),contactVertices:Object.fromEntries(t.names.map((v,i)=>[v,t.points[i]]))},
        restoredTips:bits([...t.labels],tips),availableContacts:groupNames(slots),openContacts:groupNames(open),openingPattern:original.indexOf(n)+1,
        rules:{atLeastOne:limits.positive.map(groupNames),bothOrNeither:limits.pairs.filter(([a,b])=>a&&b).map(pair=>pair.map(groupNames)),
          ...(paths?{fixedClosed:groupNames(maps.closed(limits))}:{})},
        angleConvention:'180 - 360/k degrees',vertices:solid.vertices,faces:solid.faces.map(({v,angles,templateFace})=>({v,angles,[forms?'formFace':'templateFace']:templateFace})),
        tips:solid.tips.map(({v,node})=>({v,label:t.labels[node]})),opened:solid.opened.map(({v,site})=>({v,contact:t.names[site]}))};
      const a=document.createElement('a');
      a.href=URL.createObjectURL(new Blob([JSON.stringify(record,null,2)],{type:'application/json'}));
      a.download=(triangles?'triangles-':paths?'paths-':one?'one-diamond-':diamonds?'two-disjoint-diamonds-':'pentagonal-wheel-')+n+'.json';
      a.click();
      setTimeout(()=>URL.revokeObjectURL(a.href),1500);
    };
  }
  function openLink(hash){
    const m=/^#type-(\d{1,5})(?:-(\d{1,3})-(\d{1,4}))?$/.exec(hash);
    if(!m||+m[1]<1||+m[1]>total)return false;
    choose(m[2]==null?types[+m[1]]:labelled(+m[1],+m[2],+m[3]));
    return true;
  }
  if(hasGraph)maps.setup(t=>choose(types[t.first]));
  else for(const [id,t] of [['basic',templates[0]],['extended',templates[64]]]){
    $(id).firstElementChild.insertAdjacentHTML('afterbegin',svg(graph(t,0,0,false,true)));
    const list=visible.filter(q=>(q.number===65)===(id==='extended'));
    $(id).children[1].textContent=list.length;
    $(id).children[2].textContent=list.reduce((n,q)=>n+q.cores.length,0);
    $(id).children[3].textContent=num(list.reduce((n,q)=>n+q.size,0));
    $(id).disabled=!list.length;
    if(list.length)$(id).onclick=()=>choose(types[list[0].first]);
  }
  $('core').onclick=()=>state&&coreGallery(true);
  $('rules').onclick=()=>state&&explain();
  $('prev').onclick=()=>state&&choose(types[state.n-1]);
  $('next').onclick=()=>state&&choose(types[state.n+1]);
  $('random').onclick=()=>{
    if(!state)return;
    const k=1+Math.floor(Math.random()*(total-1));
    choose(types[k>=state.n?k+1:k]);
  };
  $('details').onclick=()=>state&&details();
  for(const to of ['model','tiles','map','contacts'])$(to).onclick=()=>{if(state)switchView(to);};
  bindNavigation(()=>{if(state)switchView('model');choose(types[FaceFilter.nth(1)]);},openLink);
})();
