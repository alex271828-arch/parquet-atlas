// The canonical map ID is the identity of a body. Inventory and template are
// independent indices into that set, with no multiplication of entries.
(()=>{
  'use strict';
  const {$,num,icon,modal,field,chooser,setNumber,bindNavigation}=AtlasUI;
  const {types,templates,branches,parts}=NoContactsData;
  const by=(rows,key)=>{
    const m=new Map();
    for(const r of rows){const k=key(r);if(!m.has(k))m.set(k,[]);m.get(k).push(r);}
    return m;
  };
  const quantity=(n,s)=>num(n)+' '+s+(n===1?'':'s');
  const byName=['Diagonal box cuts','Reflected frames','Equatorial planes','Octagonal','Decagonal','Other large faces','Other small faces'];
  const variants=['','','','Decorated cube','Cut square cupola','Octagonal belts','Cut pentagonal cupola','Flat decagonal base',
    'Decagonal belts','Collars and roofs','Removable caps or collars','Prisms with a B roof','Cut triangular cupola',
    'Other · with 108° pentagons','Other · no 108° pentagons'];
  const names=['Triangle','Rectangle','Trapezoid','Parallelogram','Mixed pentagon','Equiangular pentagon',
    'Hexagon','Octagon','Decagon','Dodecagon','Hexadecagon','Icosagon'];
  const words=['333','4444','3366','3636','36666','55555','666666','8⁸','10¹⁰','12¹²','16¹⁶','20²⁰'];
  const shades=['#eef7ff','#8bc3f4','#f1c073','#b3a6e8','#59cbb2','#fb9798','#9bdbe5','#66b7d5','#ffab87','#a9d282','#cfa7dc','#e3abcb'];
  const kinds=w=>w.length>=8?[8,10,12,16,20].indexOf(w.length)+7:w.length===6?6:w.length===5?(w[0]===5?5:4):
    w.length===4?(w[0]===4?1:w[0]===w[2]?3:2):0;
  const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
  const diff=(a,b)=>a.map((x,i)=>x-b[i]);
  const times=(v,t)=>v.map(a=>a*t);
  const unit=v=>times(v,1/Math.hypot(...v));
  const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
  const normal=(v,p)=>unit(cross(diff(v[p[1]],v[p[0]]),diff(v[p[2]],v[p[0]])));
  const groupKey=t=>t.a.join('.');
  const typeName=t=>'Type '+num(t.n);
  const textCounts=a=>a.map((n,i)=>n?quantity(n,names[i].toLowerCase()):'').filter(Boolean).join(', ');
  const rectKey=t=>t.a[1]+'-'+t.a[4];
  types.forEach((t,i)=>{t.n=i+1;t.key=groupKey(t);});
  const matching=types.filter(t=>FaceFilter.ok(t.n));
  const groups=by(matching,t=>t.g),catalogue=by(matching,t=>t.key),parents=by(matching,t=>t.t);
  const faceCounts=names.map((_,i)=>[...new Set(matching.map(t=>t.a[i]))].sort((a,b)=>a-b));
  const local=branches.map((_,i)=>by(groups.get(i)||[],t=>t.key));
  let current,mode='solid',solid,lastQuery;
  function glyph(i){
    const n=[3,4,4,4,5,5,6,8,10,12,16,20][i];
    let pts=[null,[[3,8],[29,8],[29,24],[3,24]],[[1,24],[31,24],[22,8.41],[10,8.41]],
      [[1,24],[22,24],[31,8.41],[10,8.41]],[[16,1],[28,21.78],[23,30.44],[9,30.44],[4,21.78]]][i];
    if(!pts)pts=Array.from({length:n},(_,j)=>{
      const r=(2*j+(n%2?0:1))*Math.PI/n;
      return [16+14*Math.sin(r),16+(n===3?3:0)-14*Math.cos(r)];
    });
    return '<svg viewBox="0 0 32 32" aria-hidden="true"><polygon fill="'+shades[i]+'" stroke="#264861" stroke-width="1.35" stroke-linejoin="round" points="'+pts.join(' ')+'"/></svg>';
  }
  function badges(a,interactive=false){
    return a.map((n,i)=>{
      if(!n)return '';
      const desc=quantity(n,names[i].toLowerCase())+' · '+words[i];
      const tag=interactive?'button':'span';
      return '<'+tag+' class="faceCount" title="'+(interactive?'Inspect · ':'')+desc+'" '+
        (interactive?'aria-label="Inspect '+desc+'" data-face="'+i+'"':'aria-label="'+desc+'"')+'>'+glyph(i)+'<b>'+n+'</b></'+tag+'>';
    }).join('');
  }
  // An orthographic miniature of the actual model. The back view reverses the eye.
  const miniatures=new Map();
  function picture(t,back=false){
    const key=back?-t.n:t.n;
    if(miniatures.has(key))return miniatures.get(key);
    const eye=unit(times(t.eye,back?-1:1));
    const right=unit(cross(Math.abs(eye[2])>.9999?[0,1,0]:[0,0,1],eye)),up=cross(eye,right);
    const xy=t.v.map(p=>[dot(right,p),-dot(up,p)]);
    const limits=[0,1].map(i=>{const v=xy.map(p=>p[i]);return [Math.min(...v),Math.max(...v)];});
    const scale=94/Math.max(...limits.map(([a,b])=>b-a));
    const pts=xy.map(p=>p.map((v,j)=>(50+scale*(v-(limits[j][0]+limits[j][1])/2)).toFixed(2)).join(','));
    let h='<svg class="bodyPic" aria-hidden="true" viewBox="0 0 100 100" stroke="#23435c" stroke-linejoin="round">';
    for(const [v,w] of t.f){
      const n=normal(t.v,v),d=dot(n,eye);
      if(d<1e-7)continue;
      const l=.16*dot(n,up)-.12*dot(n,right)+.17*d-.14;
      const c=shades[kinds(w)].slice(1).match(/../g).map(s=>Math.max(0,Math.min(255,Math.round(parseInt(s,16)+l*154))));
      h+='<polygon fill="rgb('+c+')" points="'+v.map(i=>pts[i]).join(' ')+'"/>';
    }
    h+='</svg>';
    miniatures.set(key,h);
    return h;
  }
  function setup(){
    for(const [i,rows] of groups){
      const b=document.createElement('button'),count=new Set(rows.map(q=>q.t)).size;
      b.className='branchRow';
      b.id='branch'+i;
      b.innerHTML='<span>'+picture(rows[0])+byName[i]+'</span><span>'+count+'</span><strong>'+rows.length+'</strong>';
      b.title=branches[i]+' · '+(FaceFilter.active?quantity(rows.length,'matching type'):'Types '+num(rows[0].n)+'–'+num(rows.at(-1).n));
      b.setAttribute('aria-label',branches[i]+', '+quantity(count,'template')+', '+quantity(rows.length,'type'));
      b.onclick=()=>show(rows[0]);
      $('branches').append(b);
    }
  }
  const frameColors=['#8ac4f4','#4ac7ad','#e7a7e7','#f7bc6c','#b6b6c7','#ff8990'];
  const frameNames=['Box walls','Diagonal cuts','Reflected walls','Reflected cuts','Shared diagonal','Equatorial'];
  const plane=(t,n)=>t.g&&Math.abs(n.reduce((a,b)=>a+b,0))===3&&dot(n,n)===3?4:({1:0,3:1,9:2,27:3,6:5})[dot(n,n)];
  function frameLines(t){
    // Tight bounding boxes in the two orthonormal frames, computed on the
    // actual vertices. A shared body diagonal is normal to x+y+z=0.
    const lines=[];
    for(let k=0;k<=(t.g?1:0);k++){
      const axes=[0,1,2].map(i=>[0,1,2].map(j=>Number(i===j)-k*2/3));
      const ext=axes.map(n=>{const a=t.v.map(p=>dot(n,p));return [Math.min(...a),Math.max(...a)];});
      const corners=Array.from({length:8},(_,m)=>axes.map((_,j)=>axes.reduce((s,u,i)=>s+u[j]*ext[i][(m>>i)&1],0)));
      for(let m=0;m<8;m++)for(let i=0;i<3;i++)if(!(m>>i&1)){
        const facing=axes.map((a,j)=>j===i?null:times(a,m>>j&1?1:-1)).filter(Boolean);
        lines.push({a:corners[m],b:corners[m|1<<i],facing,k});
      }
    }
    return lines;
  }
  function drawFrames(lines,ctx,project,eye,top){
    ctx.save();
    ctx.setLineDash(top?[6,5]:[4,5]);
    ctx.lineWidth=top?1.7:1.2;
    ctx.globalAlpha=top ? .86 : .46;
    for(const {a,b,facing,k} of lines){
      if(top!==facing.some(n=>dot(n,eye)>1e-7))continue;
      ctx.strokeStyle=k?'#97387a':'#106397';
      ctx.beginPath();ctx.moveTo(...project(a));ctx.lineTo(...project(b));ctx.stroke();
    }
    ctx.restore();
  }
  function viewer(){
    const t=current,frames=mode==='frames',lines=frames?frameLines(t):[];
    const faces=t.f.map(([v,angles],node)=>{
      const kind=kinds(angles),p=t.normals?plane(t,t.normals[node]):null;
      return {v,angles,node,kind,p,color:frames?frameColors[p]:shades[kind]};
    });
    solid={vertices:t.v,faces,opened:[],tips:[],viewDirection:t.eye,frameRadius:Math.max(0,...lines.map(l=>Math.hypot(...l.a)))};
    $('frames').hidden=t.g>=3;
    $('frames').setAttribute('aria-pressed',frames);
    $('solid').setAttribute('aria-label',typeName(t)+' · '+branches[t.g]+' · '+textCounts(t.a));
    const contactMap={
      node:i=>String(i),
      describe:f=>f.p!=null?frameNames[f.p]:variants[t.s],
      draw:compare,
      frames:frames?(...args)=>drawFrames(lines,...args):null,
      legend:(_,isMap,colors,swatch)=>{
        if(isMap)return badges(t.a);
        const entries=frames?frameNames:names;
        return entries.map((title,i)=>faces.some(f=>(frames?f.p:f.kind)===i)?swatch(title,frames?frameColors[i]:shades[i]):'').join('');
      }
    };
    View.show({contactMap},solid);
    View.switchTo(mode==='compare',mode==='tiles');
    $('model').setAttribute('aria-pressed',mode==='solid');
  }
  function setMode(m){
    mode=m;
    viewer();
  }
  function compare(){
    const rows=catalogue.get(current.key),grid=$('gallery');
    grid.className=rows.length===1?'single':rows.length<=4?'few':'many';
    grid.innerHTML=rows.map(t=>'<button data-id="'+t.n+'" aria-pressed="'+(t===current)+'">'+
        '<span class="twin">'+picture(t)+picture(t,true)+'</span><strong>'+typeName(t)+'</strong><small>'+byName[t.g]+' · Template '+t.t+'</small></button>').join('');
    $('mapHint').textContent=rows.length===1?'This inventory has one type. The two views show opposite sides.':
      rows.length+' types across all branches · Two opposite views of each body. Select one for 3D.';
    $('mapbox').scrollTop=0;
    for(const b of grid.querySelectorAll('button'))b.onclick=()=>{mode='solid';show(types[+b.dataset.id-1]);};
  }
  function selectUI(){
    const t=current,rows=groups.get(t.g),inv=local[t.g],peers=inv.get(t.key);
    for(const i of groups.keys())$('branch'+i).setAttribute('aria-pressed',i===t.g);
    $('selectors').replaceChildren();
    if(t.g<3){
      const pick=document.createElement('button');
      pick.className='pick';
      pick.setAttribute('aria-haspopup','dialog');
      pick.innerHTML='<span>'+glyph(1)+quantity(t.a[1],'rectangle')+'</span><span>'+glyph(4)+quantity(t.a[4],'B pentagon')+'</span>'+icon('gallery');
      pick.title='Select a cell by rectangles and mixed pentagons';
      pick.onclick=matrix;
      $('selectors').append(pick);
    }else{
      const choices=by(rows,q=>q.s);
      chooser(field('','Variant'),'Construction variant',[...choices].map(([s,v])=>({value:s,title:variants[s]+' · '+v.length})),t.s,
        s=>show(choices.get(+s)[0]),true);
    }
    const strip=$('strip');
    strip.innerHTML=badges(t.a,true);
    for(const b of strip.querySelectorAll('button'))b.onclick=()=>{
      if(mode==='compare')setMode('solid');
      View.inspect(solid.faces.find(f=>f.kind===+b.dataset.face));
    };
    $('inventory').innerHTML=icon('gallery')+'Inventory '+([...inv.keys()].indexOf(t.key)+1)+' of '+inv.size;
    $('inventory').title='Browse inventories in '+branches[t.g].toLowerCase();
    $('match').textContent=catalogue.get(t.key).length===1?'Opposite views':'Compare all ('+catalogue.get(t.key).length+')';
    $('arrangements').innerHTML=peers.map((q,i)=>'<button data-n="'+q.n+'" aria-pressed="'+(q===t)+
      '" aria-label="Arrangement '+(i+1)+' of '+peers.length+', '+typeName(q)+'">'+picture(q)+'<span>'+num(q.n)+'</span></button>').join('');
    for(const b of $('arrangements').querySelectorAll('button'))b.onclick=()=>{if(mode==='compare')mode='solid';show(types[+b.dataset.n-1]);};
    $('template').innerHTML=icon('gallery')+'Template '+t.t+' · '+quantity(parents.get(t.t).length,'type');
  }
  function show(t,scroll=true){
    if(!FaceFilter.allow(t.n))return;
    const first=!current;
    current=t;
    if(t.g>=3&&mode==='frames')mode='solid';
    if(location.hash!=='#type-'+t.n)history.replaceState(null,'','#type-'+t.n);
    $('prev').disabled=t.n===1;
    $('next').disabled=t.n===types.length;
    $('type-input').innerHTML='<label class="count-input">Type <input aria-label="Type number"> of '+num(types.length)+'</label>';
    setNumber($('type-input').querySelector('input'),t.n,types.length,n=>show(types[n-1]));
    $('stats').innerHTML=[[t.v.length,'vertices'],[t.v.length+t.f.length-2,'edges'],[t.f.length,'faces']].map(([n,label])=>'<span><strong>'+n+'</strong> '+label+'</span>').join('');
    $('status').hidden=true;
    selectUI();viewer();View.reset();FaceFilter.pager();
    if(!first&&scroll&&matchMedia('(max-width:900px)').matches&&$('stage').getBoundingClientRect().top<0)
      $('workspace').scrollIntoView({block:'nearest'});
  }
  function choose(t){
    $('dialog').close();
    if(mode==='compare')mode='solid';
    show(t);
  }
  function matrix(){
    const t=current,rows=groups.get(t.g),sets=by(rows,rectKey);
    const axis=i=>[...new Set(rows.map(q=>q.a[i]))].sort((a,b)=>a-b);
    const R=axis(1),B=axis(4);
    const th=q=>'<th scope="col">'+q+'</th>';
    const row=r=>'<tr><th scope="row">'+r+'</th>'+B.map(b=>{
      const v=sets.get(r+'-'+b);
      return v?'<td><button aria-pressed="'+v.includes(t)+'" data-n="'+v[0].n+'" aria-label="'+
        quantity(r,'rectangle')+', '+quantity(b,'mixed pentagon')+', '+quantity(v.length,'type')+'">'+v.length+'</button></td>':'<td>–</td>';
    }).join('')+'</tr>';
    modal(byName[t.g]+' · '+quantity(rows.length,'type'),
      '<p>Rows count rectangles. Columns count mixed pentagons B. Select a cell to see the first type with those exact counts.</p>'+
      '<div class="axes">'+glyph(1)+' Rectangles × '+glyph(4)+' B pentagons</div><div class="matrix"><table><thead><tr>'+th('R / B')+
      B.map(th).join('')+'</tr></thead><tbody>'+R.map(row).join('')+'</tbody></table></div>'+
      '<button class="bordered" id="cellSearch">'+icon('gallery')+'Browse the selected cell</button>');
    $('dialog').dataset.mode='matrix';
    for(const b of $('content').querySelectorAll('[data-n]'))b.onclick=()=>choose(types[+b.dataset.n-1]);
    $('cellSearch').onclick=()=>{ $('dialog').close();browse({group:t.g,query:{1:t.a[1],4:t.a[4]}}); };
  }
  function browse({group=-1,query={},template=0,sub=-1,page=null,all=false}={}){
    query={...query};
    const size=8;
    modal(template?'Template '+template+' · '+quantity(parents.get(template).length,'type'):'Search face inventories',
      '<div class="filterBar"><div id="branchFilter"></div><div id="variantFilter"></div><button id="clear" class="plain">Clear filters</button></div>'+
      '<div id="counts"></div><div class="resultNav"><span id="total" role="status"></span><div id="pages"></div></div>'+
      '<div id="results"></div>');
    const dialog=$('dialog');
    dialog.dataset.mode='inventory';
    const renderPick=(node,label,options,value,change)=>{
      node.replaceChildren();
      chooser(node,label,options,value,v=>change(+v),true);
    };
    function scope(){
      renderPick($('branchFilter'),'Search construction',[{title:'All branches',value:-1},...[...groups.keys()].map(i=>({title:byName[i],value:i}))],group,
        v=>{group=v;sub=-1;template=0;page=0;scope();draw();});
      const extra=$('variantFilter');
      extra.replaceChildren();
      if(group>=3){
        renderPick(extra,'Search variant',[{title:'All variants',value:-1},...[...by(groups.get(group),q=>q.s).keys()].map(s=>({title:variants[s],value:s}))],sub,v=>{sub=v;page=0;draw();});
      }else if(group<0)extra.textContent='Counts are exact. Any allows every count.';
      else extra.textContent='Use zero to exclude a face shape.';
      if(template){
        $('branchFilter').hidden=true;extra.textContent=branches[group]+' · within this template';
      }
    }
    function countFields(){
      $('counts').innerHTML=names.map((s,i)=>'<label title="'+s+' · '+words[i]+'">'+glyph(i)+'<span>'+s+'</span><span class="select">'+
        '<select aria-label="'+s+' count" data-kind="'+i+'"><option value="">Any</option>'+
        faceCounts[i].map(n=>'<option '+(query[i]===n?'selected':'')+'>'+n+'</option>').join('')+'</select></span></label>').join('');
      for(const el of $('counts').querySelectorAll('select')){
        const update=()=>el.closest('label').classList.toggle('chosen',el.value!=='');
        update();
        el.onchange=()=>{
          if(el.value==='')delete query[el.dataset.kind];else query[el.dataset.kind]=+el.value;
          update();page=0;draw();
        };
      }
    }
    function draw(){
      const items=(template?parents.get(template):group<0?matching:groups.get(group)).filter(q=>
          (sub<0||q.s===sub)&&Object.keys(query).every(i=>q.a[i]===query[i]));
      const list=[...by(items,q=>q.key).values()];
      $('total').textContent=quantity(items.length,'type')+' · '+num(list.length)+(list.length===1?' inventory':' inventories');
      page=page??Math.max(0,Math.floor(list.findIndex(a=>a.includes(current))/size));
      page=Math.min(Math.max(0,Math.ceil(list.length/size)-1),page);
      const count=Math.ceil(list.length/size),pages=$('pages');
      pages.replaceChildren();
      if(count>1){
        pages.innerHTML='<button id="pagePrev" class="bordered" aria-label="Previous inventories">'+icon('left')+'</button><div id="ranges"></div>'+
          '<button id="pageNext" class="bordered" aria-label="Next inventories">'+icon('right')+'</button>';
        const go=j=>{page=j;draw();dialog.scrollTop=0;};
        renderPick($('ranges'),'Inventory range',Array.from({length:count},(_,j)=>({value:j,title:num(j*size+1)+'–'+num(Math.min((j+1)*size,list.length))})),page,go);
        $('pagePrev').disabled=page===0;$('pageNext').disabled=page+1>=count;
        $('pagePrev').onclick=()=>go(page-1);$('pageNext').onclick=()=>go(page+1);
      }
      $('results').innerHTML=!items.length?
        '<p class="nothing">No bodies have this combination. Change a count to Any or clear the filters.</p>':
        list.slice(size*page,size*(page+1)).map(a=>{
          const kinds=[...new Set(a.map(t=>byName[t.g]))];
          return '<div class="invRow"><div><div class="badges">'+badges(a[0].a)+'</div><small>'+kinds.join(' · ')+' · '+quantity(a.length,'type')+'</small></div><div class="choicesRow">'+
          a.map(t=>'<button aria-label="'+typeName(t)+', '+byName[t.g]+'" aria-pressed="'+(t===current)+'" data-n="'+t.n+'" title="'+typeName(t)+' · '+branches[t.g]+'">'+
            picture(t)+'<span>'+num(t.n)+'</span></button>').join('')+'</div></div>';
        }).join('');
      for(const b of $('results').querySelectorAll('button'))b.onclick=()=>{
        if(all)lastQuery={all,group,query:{...query},page,sub};
        choose(types[+b.dataset.n-1]);
      };
    }
    $('clear').onclick=()=>{
      query={};if(all){group=-1;sub=-1;lastQuery=null;}else sub=-1;
      page=0;scope();countFields();draw();
    };
    scope();countFields();draw();
  }
  function explain(){
    const t=current;
    const groupInfo=[
      'A box has six possible wall directions. Eight additional planes can trim corners along the body diagonals. Some of these planes can be absent.',
      'Take the directions of a box and its body diagonals. Reflect them in the plane x + y + z = 0. The two sets share a pair of opposite diagonal directions.',
      'Begin with both reflected sets of cubic directions. The extra faces have outward normals given by permutations of (1, 1, −2) and their negatives. These directions lie in the plane x + y + z = 0.',
      'Every type in this construction has at least one octagon and a distinct template. One type in the full register also has a 16-sided face.',
      'Each type has at least one decagon. The full register of cut pentagonal cupolas includes one type with a 20-sided face.',
      'These bodies have a face with at least twelve sides, and no octagon or decagon.',
      'All faces have at most six sides. The three groups described by cubic directions have already been assigned.'
    ];
    const rows=groups.get(t.g);
    const frameNote='<p>Choose Frames to see the bounding box in each orientation. The wire outlines follow the body as you rotate. The colored faces identify which planes are active. Type data lists their normal vectors.</p>';
    const subrows=[...by(rows,t=>t.s)].map(([s,a])=>'<button data-n="'+a[0].n+'" aria-pressed="'+(s===t.s)+'">'+
        picture(a[0])+'<span>'+parts[s]+'</span><b>'+a.length+'</b></button>').join('');
    modal(branches[t.g],'<p>'+groupInfo[t.g]+'</p>'+(t.g<3?frameNote:'<div class="partList">'+subrows+'</div>')+
      '<h3>How the branches fit together</h3><p>These are construction groups from the register. Each template belongs to one branch. Every core here gives one type because there are no ordinary pentagon contacts to open.</p>'+
      '<p>The current body comes from Template '+t.t+' and first occurs in pass '+t.pass+'.</p>');
    for(const b of $('content').querySelectorAll('[data-n]'))b.onclick=()=>choose(types[+b.dataset.n-1]);
  }
  function details(){
    const t=current;
    const fields=[['Construction',branches[t.g]],...(t.g>=3?[['Variant',parts[t.s]]]:[]),
      ['Template',t.t+' of 650'],['Inventory',textCounts(t.a)],['Arrangement',catalogue.get(t.key).indexOf(t)+1+' of '+catalogue.get(t.key).length+' across all branches'],
      ['First census pass',t.pass],['Map ID',t.id],['Template ID',templates[t.t-1]]];
    const table=(title,head,rows)=>'<details><summary>'+title+' ('+rows.length+')</summary><div class="scrollTable"><table><thead><tr><th>ID</th>'+
      head.map(h=>'<th>'+h+'</th>').join('')+'</tr></thead><tbody>'+rows.map((row,i)=>'<tr><td>'+i+'</td>'+
      row.map(v=>'<td>'+v+'</td>').join('')+'</tr>').join('')+'</tbody></table></div></details>';
    modal(typeName(t)+' of 2,257','<dl class="props">'+fields.map(([k,v])=>'<dt>'+k+'</dt><dd>'+v+'</dd>').join('')+'</dl>'+
      '<h3>Displayed realization</h3><p>Face cycles run outwards. The label <i>k</i> denotes an interior angle of 180° − 360°/<i>k</i>. The coordinates give one realization.</p>'+
      table('Vertex coordinates',['x','y','z'],t.v.map(p=>p.map(x=>+x.toFixed(7))))+
      table('Face cycles',['Vertices','Angle labels',...(t.normals?['Normal']:[])],t.f.map(([v,w],i)=>[v.join(' '),w.join(' '),...(t.normals?[t.normals[i].join(' ')]:[])]))+
      '<div class="downloads"><button class="bordered" id="download">'+icon('download')+'Download JSON</button><a href="no-contacts.csv" download>All types (CSV)</a></div>');
    $('download').onclick=()=>{
      const record={family:'No pentagon contacts',familyNumber:t.n,construction:branches[t.g],variant:parts[t.s],mapId:t.id,firstPass:t.pass,
        templateNumber:t.t,templateId:templates[t.t-1],inventory:Object.fromEntries(names.map((s,i)=>[s,t.a[i]])),
        angleConvention:'180 - 360/k degrees',vertices:t.v,faces:t.f.map(([v,angles],i)=>({v,angles,normal:t.normals?.[i]}))};
      const a=document.createElement('a');
      a.href=URL.createObjectURL(new Blob([JSON.stringify(record,null,2)],{type:'application/json'}));
      a.download='no-pentagon-contacts-'+t.n+'.json';a.click();
      setTimeout(()=>URL.revokeObjectURL(a.href),1500);
    };
  }
  setup();
  if(FaceFilter.active)$('searchAll').lastChild.textContent='Search matches';
  $('inventory').onclick=()=>browse({group:current.g});
  $('searchAll').onclick=()=>browse(lastQuery||{all:true,page:0});
  $('template').onclick=()=>browse({group:current.g,template:current.t});
  $('explain').onclick=explain;$('details').onclick=details;
  $('model').onclick=()=>setMode('solid');
  $('tiles').onclick=()=>setMode('tiles');
  $('frames').onclick=()=>setMode('frames');
  $('match').onclick=$('map').onclick=()=>{
    setMode('compare');
    if(matchMedia('(max-width:900px)').matches)$('workspace').scrollIntoView({block:'nearest'});
  };
  $('prev').onclick=()=>show(types[current.n-2]);
  $('next').onclick=()=>show(types[current.n]);
  $('random').onclick=()=>{
    const n=1+Math.floor(Math.random()*(types.length-1));
    show(types[n>=current.n?n:n-1]);
  };
  bindNavigation(()=>{lastQuery=null;mode='solid';show(matching[0]);},hash=>{
    const m=/^#type-(\d{1,4})$/.exec(hash);
    if(!m||!types[+m[1]-1])return false;
    show(types[+m[1]-1]);return true;
  });
})();
