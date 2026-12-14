// The 16 early passes are disjoint. A parameter address and a type number
// both select the same immutable angle-labelled map in this register.
const PrismIndex=(()=>{
  'use strict';
  const {seeds,types}=PrismData;
  const names=['F · Nonagon','30-heptagon','O · Octagon','H · Hexagon','H′ · Heptagon',
    'Mixed eleven-gon','Mixed octagon','Symmetric decagon','Unequal decagon','Mixed nonagon',
    'Right octagon','P · Pentagon','K · Hexagon','G · Heptagon','S · Hexagon','W · Heptagon'];
  const branches=['Bare right prism','Wall attachments','Slabs'];
  const bands={plain:'No band',triangle:'Triangular band',trapezoid:'Trapezoidal band'};
  const symbols={T:'Triangle',Z:'Trapezoid',R:'Rectangle'};
  const roles={base:['Base','#72b9eb'],wall:['Wall','#d2e6f6'],A:['Wall A','#4cc9aa'],B:['Wall B','#ffb364'],
    band:['Extension','#b7a1ed'],top:['Top','#b7a1ed'],T:['Triangle','#ffbc6b'],Z:['Trapezoid','#56c9af'],
    R:['Rectangle','#94c9ef'],wide:['Widening panel','#dcebf5']};
  const cap=s=>s[0].toUpperCase()+s.slice(1);
  const letter=i=>'AB'[i];
  types.forEach((t,i)=>t.n=i+1);
  const rows=seeds.map(({name,word},i)=>{
    const all=types.filter(t=>t.seed===name&&(typeof FaceFilter==='undefined'||FaceFilter.ok(t.n)));
    return {name,word,title:names[i],all,cells:branches.map((_,k)=>all.filter(t=>t.kind===k))};
  }).filter(r=>r.all.length);
  const row=t=>rows.find(r=>r.name===t.seed);
  const cell=t=>row(t).cells[t.kind];
  function params(t){
    if(t.kind===0)return [];
    if(t.kind===2)return [['First band',t.pattern],['Second band',t.upper||'No band']];
    const entries=['K','P'].includes(t.seed)?[['Profile',bands[t.profile]]]:[];
    t.ends.forEach((end,i)=>entries.push(['Wall '+letter(i),end==='none'?'Ends in ridge':cap(end)]));
    return entries;
  }
  // Each successive menu is conditioned on the exact prefix. Whenever
  // possible, keep the rest of the user's choices while changing a prefix.
  function menus(t){
    const address=params(t);
    let pool=cell(t);
    return address.map(([label,value],i)=>{
      const options=[...new Set(pool.map(q=>params(q)[i][1]))].map(v=>{
        const group=pool.filter(q=>params(q)[i][1]===v);
        const match=group.find(q=>params(q).slice(i+1).every(([,x],j)=>x===address[i+1+j][1]));
        return {value:v,title:v,target:match||group[0]};
      });
      pool=pool.filter(q=>params(q)[i][1]===value);
      return {label,value,options};
    });
  }
  function part(t,i){
    if(i===0||t.bases?.includes(i))return ['base',i?'Opposite base':'Starting face',String(i)];
    if(t.kind===2){
      if(i===t.faces.length-1)return ['top','Top face',String(i)];
      const lower=t.shrinkingFaces.indexOf(i),upper=t.upperFaces.indexOf(i);
      if(lower>=0)return [t.pattern[lower],'First band · Panel '+(lower+1),'L'+(lower+1)];
      if(upper>=0)return [t.upper[upper],'Second band · Panel '+(upper+1),'U'+(upper+1)];
      return ['wide','Widening panel',String(i)];
    }
    if(t.kind===1){
      if(t.band.includes(i))return ['band',bands[t.profile],String(i)];
      const j=t.groups.findIndex(g=>g.includes(i));
      if(j>=0)return [letter(j),'Wall '+letter(j)+' · '+t.ends[j],letter(j)+(t.groups[j].length>1?t.groups[j].indexOf(i)+1:'')];
    }
    return ['wall','Prism wall',String(i)];
  }
  function model(t,tiled=false){
    const faces=t.faces.map((v,i)=>{
      const [role,description,label]=part(t,i);
      const color=tiled&&!t.tiles[i]?FaceInspector.tileColors[v.length]:roles[role][1];
      return {v,angles:t.angles[i],node:i,role,description,label,tiles:t.tiles[i],color};
    });
    return {vertices:t.vertices,faces,opened:[],tips:[],viewDirection:t.eye};
  }
  function record(t){
    return {family:'Prisms and slabs',familyNumber:t.n,firstPass:t.seed,mapId:t.id,construction:branches[t.kind],
      baseWord:row(t).word,parameters:Object.fromEntries(params(t)),sites:t.sites,wallEnds:t.ends,wallFaces:t.groups,
      bandFaces:t.band,shrinkingFaces:t.shrinkingFaces,upperFaces:t.upperFaces,angleConvention:'180 - 360/k degrees',
      vertices:t.vertices,faces:model(t).faces.map(({v,angles,description,tiles})=>({v,angles,description,tiles}))};
  }
  return {types,rows,row,cell,branches,roles,symbols,bands,params,menus,part,model,record,letter};
})();

(()=>{
  'use strict';
  const {$,icon,modal,setNumber,chooser,field,bindNavigation,plur}=AtlasUI;
  const {types,rows,row,cell,branches,roles,symbols,bands,params,menus,part,model,record,letter}=PrismIndex;
  const {tileColors}=FaceInspector;
  let current,solid,mode='solid';
  const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
  const sub=(a,b)=>a.map((x,i)=>x-b[i]);
  const unit=v=>v.map(x=>x/Math.hypot(...v));
  const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
  // The face diagram and model miniatures use the same orthogonal projection.
  function projection(vertices,eye,padding){
    const right=unit(cross(Math.abs(eye[2])>.9999?[0,1,0]:[0,0,1],eye)),up=cross(eye,right);
    const plane=p=>[dot(right,p),-dot(up,p)];
    const coords=vertices.map(plane);
    const box=[0,1].map(i=>[Math.min(...coords.map(p=>p[i])),Math.max(...coords.map(p=>p[i]))]);
    const scale=(100-2*padding)/Math.max(...box.map(([a,b])=>b-a));
    return p=>plane(p).map((x,i)=>+(50+scale*(x-(box[i][0]+box[i][1])/2)).toFixed(3));
  }
  const poly=(points,fill,width)=>'<polygon points="'+points.join(' ')+'" fill="'+fill+'" stroke-width="'+width+'"/>';
  function basePic(t,large=false){
    const v=t.faces[0].map(i=>t.vertices[i]),sites=large?t.sites:null;
    const project=projection(v,[0,0,1],sites?20:5),pts=v.map(project);
    let h='<svg viewBox="0 0 100 100" class="basePic" aria-hidden="true" stroke="#28516a" stroke-linejoin="round">';
    for(const p of t.tiles[0])h+=poly(p.map(project),tileColors[p.length],large?0.85:1.75);
    h+=poly(pts,'none',large?1.5:4);
    sites?.forEach((i,j)=>{
      const a=pts[i],b=pts[(i+1)%pts.length],d=unit(sub(b,a)),key=letter(j);
      const x=(a[0]+b[0])/2+d[1]*11,y=(a[1]+b[1])/2-d[0]*11;
      h+='<path d="M'+a+'L'+b+'" stroke-width="4.5" stroke="'+roles[key][1]+'"/>'+
        '<text x="'+x+'" y="'+y+'" font-size="14" text-anchor="middle" dominant-baseline="central" fill="#123a52" stroke="none">'+key+'</text>';
    });
    return h+'</svg>';
  }
  const pictures=new Map();
  function miniature(t,back=false){
    const key=back?-t.n:t.n;
    if(pictures.has(key))return pictures.get(key);
    const eye=unit(t.eye.map(x=>back?-x:x)),project=projection(t.vertices,eye,4);
    let h='<svg class="mini" viewBox="0 0 100 100" aria-hidden="true" stroke="#25455e" stroke-linejoin="round">';
    for(const [i,f] of t.faces.entries()){
      const pts=f.map(j=>t.vertices[j]),[a,b,c]=pts;
      if(dot(cross(sub(b,a),sub(c,a)),eye)<=1e-8)continue;
      h+=poly(pts.map(project),roles[part(t,i)[0]][1],1.25);
    }
    h+='</svg>';
    pictures.set(key,h);
    return h;
  }
  function table(){
    for(const [j,el] of $('census').querySelectorAll('thead span').entries())
      el.textContent=rows.reduce((n,r)=>n+r.cells[j].length,0);
    $('seeds').innerHTML=rows.map((r,i)=>'<tr><th scope="row"><button data-row="'+i+'" title="Compare '+plur(r.all.length,'type')+'" aria-label="'+r.title+' · Compare '+plur(r.all.length,'type')+'">'+
      basePic(r.all[0])+r.title+'</button></th>'+r.cells.map((group,j)=>'<td>'+(group.length?
      '<button data-cell="'+i+'-'+j+'" aria-label="'+r.title+' · '+branches[j]+' · '+plur(group.length,'type')+'" '+
      (group.length>1?'aria-haspopup="dialog" ':'')+'title="'+(group.length>1?'Choose from '+group.length+' types':'Show Type '+group[0].n)+'">'+group.length+'</button>':'–')+'</td>').join('')+'</tr>').join('');
    for(const b of $('seeds').querySelectorAll('[data-cell]'))b.onclick=()=>{
      const [i,j]=b.dataset.cell.split('-').map(Number),group=rows[i].cells[j];
      if(group.length===1)choose(group[0]);
      else browse(group);
    };
    for(const b of $('seeds').querySelectorAll('[data-row]'))b.onclick=()=>{
      const r=rows[+b.dataset.row];
      compareRow(r.all.includes(current)?current:r.all[0]);
    };
  }
  function render(){
    const t=current,tiled=mode==='tiles';
    solid=model(t,tiled);
    const contactMap={
      describe:f=>f.description,node:i=>solid.faces[i].label,draw:compare,
      legend:(_,isMap,colors,swatch)=>{
        if(isMap)return 'Select a type to open its 3D model';
        return Object.entries(roles).filter(([role])=>solid.faces.some(f=>f.role===role))
          .map(([role,[name,color]])=>'<button data-role="'+role+'" title="Inspect '+name.toLowerCase()+'">'+swatch(name,color)+'</button>').join('');
      }
    };
    $('solid').setAttribute('aria-label','Type '+t.n+' · '+row(t).title+' · '+[branches[t.kind],...params(t).map(a=>a.join(' '))].join(' · '));
    View.show({contactMap},solid);
    View.switchTo(mode==='compare',tiled);
    for(const b of $('legend').querySelectorAll('button'))b.onclick=()=>View.inspect(solid.faces.find(f=>f.role===b.dataset.role));
  }
  // The same list is used for a cell's chooser and the whole-row comparison.
  function panelStrip(word){
    if(!word)return '<span class="direct">No second band</span>';
    const shapes={T:'2,15 16,15 9,3',Z:'1,15 17,15 12,5 6,5',R:'2,15 16,15 16,3 2,3'};
    return '<span class="panels" title="'+word.split('').map(c=>symbols[c]).join(', ')+'">'+word.split('').map(c=>
      '<svg aria-hidden="true" viewBox="0 0 18 18" stroke="#25455e">'+poly([shapes[c]],roles[c][1],1)+'</svg>').join('')+
      '<span>'+word+'</span></span>';
  }
  function caption(t){
    if(!t.kind)return 'Bare right prism';
    if(t.kind===2)return panelStrip(t.pattern)+panelStrip(t.upper);
    return t.ends.map((x,i)=>'<span><b style="background:'+roles[letter(i)][1]+'">'+letter(i)+'</b> '+(x==='none'?'Band ridge':x)+'</span>').join('');
  }
  function cards(target,group){
    let section='',html='';
    for(const t of group){
      const title=branches[t.kind]+(t.kind===1&&['P','K'].includes(t.seed)?' · '+bands[t.profile]:'');
      if(title!==section){
        html+=(section?'</div>':'')+'<h3>'+title+'</h3><div class="cardGrid">';
        section=title;
      }
      html+='<button data-id="'+t.n+'" aria-pressed="'+(current===t)+'" aria-label="Type '+t.n+' · '+title+' · '+params(t).flat().join(' ')+'">'+
        '<span class="pair">'+miniature(t)+miniature(t,true)+'</span><strong>Type '+t.n+'</strong><span class="caption">'+caption(t)+'</span></button>';
    }
    target.innerHTML=html+'</div>';
    for(const b of target.querySelectorAll('[data-id]'))b.onclick=()=>choose(types[+b.dataset.id-1]);
  }
  function browse(group){
    const t=group[0];
    modal(row(t).title+' · '+plur(group.length,'type'),
      '<p class="intro">'+(t.kind===2?'The strips give the first and second bands. T is a triangle, Z a trapezoid and R a rectangle. ':
      t.sites.length>1?'A and B identify the available walls of the prism. ':'A marks the wall that carries the attachment. ')+'Each pair shows opposite views. Select a type to open it.</p><div id="cellGallery"></div>');
    $('dialog').dataset.mode='patterns';
    cards($('cellGallery'),group);
  }
  function compare(){
    const r=row(current),gallery=$('gallery');
    gallery.innerHTML='<h2>'+r.title+' · '+plur(r.all.length,'type')+'</h2><p class="intro">Two opposite views of each type</p><div id="rows"></div>';
    cards($('rows'),r.all);
    const box=$('mapbox'),b=gallery.querySelector('[aria-pressed=true]');
    box.scrollTop=0;
    if(b.getBoundingClientRect().bottom>box.getBoundingClientRect().bottom)
      box.scrollTop=b.getBoundingClientRect().top-box.getBoundingClientRect().top-box.clientHeight/3;
  }
  function compareRow(t){
    mode='compare';show(t);reveal();
  }
  function parameters(){
    const t=current,r=row(t),same=cell(t);
    for(const [i,tr] of Array.from($('seeds').rows).entries()){
      tr.cells[0].classList.toggle('active',rows[i]===r);
      tr.cells[0].firstElementChild.setAttribute('aria-pressed',rows[i]===r);
      for(let j=0;j<3;j++)tr.cells[j+1].firstElementChild?.setAttribute('aria-pressed',rows[i]===r&&j===t.kind);
    }
    $('constructionName').textContent=branches[t.kind];
    $('base').innerHTML=basePic(t,true)+'<span>Inspect base</span>';
    $('base').title='Inspect '+r.title+' · '+r.word.join(' · ');
    $('base').setAttribute('aria-label','Inspect '+r.title+' base');
    $('selectors').replaceChildren();
    if(!t.kind){
      $('selectors').innerHTML='<strong>'+r.title+'</strong><span class="word">'+r.word.join(' · ')+'</span>'+
        '<p>Two matching bases joined by '+r.word.length+' rectangular walls.</p>';
    }
    for(const {label,value,options} of menus(t)){
      const slot=field('',label);
      chooser(slot,label,options,value,v=>show(options.find(o=>o.value===v).target));
    }
    if(t.kind===2){
      const key=document.createElement('p');
      key.textContent='T triangle · Z trapezoid · R rectangle';
      $('selectors').append(key);
    }
    $('compare').innerHTML=icon('gallery')+(t.kind?'Variant '+(same.indexOf(t)+1)+' of '+same.length:'Compare '+plur(r.all.length,'type'));
    $('compare').hidden=r.all.length===1;
    if(t.kind)$('compare').setAttribute('aria-haspopup','dialog');else $('compare').removeAttribute('aria-haspopup');
    $('compare').onclick=()=>t.kind?browse(same):compareRow(t);
    $('compare').title=t.kind?'Browse all '+same.length+' variants in this cell':'Compare all types with this starting face';
    $('explain').innerHTML=icon('book')+(t.kind===2?'Band guide':t.kind?'Wall guide':'Construction');
  }
  function explain(){
    const t=current;
    const guide=$('help').content.querySelector('[data-guide="'+t.kind+'"]');
    const notes={
      F:'The two eligible sides are interchangeable. The Atlas lists each pair of ends once, including the case where only one wall carries a cap.',
      'mixed octagon':'The eligible walls are opposite and interchangeable. Their two ends form an unordered pair.',
      Hp:'The two walls have distinct positions on the heptagon. Exchanging their ends can change the type.',
      K:'A is the crown and B is the floor. The rectangular wall widths constrain which ends can occur together. With a trapezoidal band, an alternative choice of base may exchange the two ends and their ridge directions. The Atlas lists each resulting map once.'
    };
    const text=t.kind===1&&notes[t.seed]?'<p>'+notes[t.seed]+'</p>':'';
    const order=t.kind===2?'<p>Labels L1 to L6 follow the narrowing panels. U1 to U6 follow the optional upper band. The letters are read from the marked starting panel in the census order.</p>':'';
    modal(row(t).title,guide.innerHTML+text+order+
      '<h3>Starting face</h3><p>The cyclic angle labels are '+row(t).word.join(' · ')+'. Each label <i>k</i> represents 180° − 360°/<i>k</i>.</p>'+
      '<button id="seeBase" class="bordered">Inspect base</button>');
    $('seeBase').onclick=()=>{$('dialog').close();inspectBase();};
  }
  function inspectBase(){
    if(mode==='compare'){mode='solid';render();}
    View.inspect(solid.faces[0]);
  }
  function details(){
    const t=current,r=row(t),data=record(t);
    const fields=[['Starting face',r.title],['Angle labels',r.word.join(' · ')],['Construction',branches[t.kind]],...params(t),
      ['First census pass',t.seed],['Map ID',t.id]];
    const table=(name,head,list)=>'<details><summary>'+name+' ('+list.length+')</summary><div class="scrollTable"><table><thead><tr><th>ID</th>'+
      head.map(x=>'<th>'+x+'</th>').join('')+'</tr></thead><tbody>'+list.map((line,i)=>'<tr><td>'+i+'</td>'+line.map(v=>'<td>'+v+'</td>').join('')+'</tr>').join('')+'</tbody></table></div></details>';
    modal('Type '+t.n+' of 155','<dl class="properties">'+fields.map(([k,v])=>'<dt>'+k+'</dt><dd>'+v+'</dd>').join('')+'</dl>'+
      '<h3>Displayed realization</h3><p>Face cycles run outwards. The angle label <i>k</i> denotes 180° − 360°/<i>k</i>. The JSON includes a dissection of every mixed face.</p>'+
      table('Vertex coordinates',['x','y','z'],t.vertices.map(p=>p.map(x=>+x.toFixed(7))))+
      table('Face cycles',['Part','Vertices','Angle labels'],data.faces.map(f=>[f.description,f.v.join(' '),f.angles.join(' ')]))+
      '<div class="downloads"><button class="bordered" id="download">'+icon('download')+'Download JSON</button><a href="prisms.csv" download>All types (CSV)</a></div>');
    $('download').onclick=()=>{
      const link=document.createElement('a');
      link.href=URL.createObjectURL(new Blob([JSON.stringify(data,null,2)],{type:'application/json'}));
      link.download='prisms-and-slabs-'+t.n+'.json';link.click();
      setTimeout(()=>URL.revokeObjectURL(link.href),1500);
    };
  }
  function reveal(){
    if(matchMedia('(max-width:900px)').matches)$('workspace').scrollIntoView({block:'nearest'});
  }
  function choose(t){
    if($('dialog').open)$('dialog').close();
    if(mode==='compare')mode='solid';
    show(t);reveal();
  }
  function show(t){
    if(!FaceFilter.allow(t.n))return;
    current=t;
    if(location.hash!=='#type-'+t.n)history.replaceState(null,'','#type-'+t.n);
    $('prev').disabled=t.n===1;
    $('next').disabled=t.n===types.length;
    $('type-input').innerHTML='<label class="count-input">Type <input aria-label="Type number"> of '+types.length+'</label>';
    setNumber($('type-input').querySelector('input'),t.n,types.length,n=>show(types[n-1]));
    const v=t.vertices.length,f=t.faces.length;
    $('stats').innerHTML=[[v,'vertices'],[v+f-2,'edges'],[f,'faces']].map(([n,label])=>'<span><strong>'+n+'</strong> '+label+'</span>').join('');
    $('status').hidden=true;
    parameters();render();View.reset();FaceFilter.pager();
  }
  table();
  $('model').onclick=()=>{mode='solid';render();};
  $('tiles').onclick=()=>{mode='tiles';render();};
  $('map').onclick=()=>compareRow(current);
  $('base').onclick=inspectBase;
  $('explain').onclick=explain;
  $('details').onclick=details;
  $('prev').onclick=()=>show(types[current.n-2]);
  $('next').onclick=()=>show(types[current.n]);
  $('random').onclick=()=>show(types[(current.n+Math.floor(Math.random()*(types.length-1)))%types.length]);
  bindNavigation(()=>{
    mode='solid';
    if($('labels').getAttribute('aria-pressed')==='true')$('labels').click();
    show(types[FaceFilter.nth(1)-1]);$('chooser').scrollTop=0;
  },hash=>{
    const m=/^#type-(\d{1,3})$/.exec(hash);
    if(!m||!types[+m[1]-1])return false;
    show(types[+m[1]-1]);return true;
  });
})();
