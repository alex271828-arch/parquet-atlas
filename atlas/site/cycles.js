// One representative per orbit of the full angle-labelled template.
const CycleIndex=(()=>{
  'use strict';
  const {types,templates}=CycleData;
  const graphs=['Four-cycle','Eight-cycle','Triangular prism','Prism minus one lateral edge','Square antiprism'];
  const siteNames='PQRS';
  const states={F:'Face',T:'Fourfold tip',X:'Ridge X',Y:'Ridge Y'};
  const graph=t=>graphs[t.shape-18];
  const form=t=>templates[t.template-1];
  // Keep the complete template in exported records and filter only the
  // choice sets. A template's first matching type can lie inside its block.
  const batch=f=>types.slice(f.first-1,f.first-1+f.count).filter(t=>typeof FaceFilter==='undefined'||FaceFilter.ok(t.n));
  const group=t=>templates.filter(f=>f.shape===t.shape&&batch(f).length);
  const colors={Triangle:'#7bbcec',Trapezoid:'#58c9b0',Rectangle:'#ffbf73',Octagon:'#b49cea'};
  const kind=w=>w[0]===8?'Octagon':w[0]===4?'Rectangle':w.length===3?'Triangle':'Trapezoid';
  function model(t) {
    const f=form(t);
    const faces=t.faces.map((v,i)=>{
      const angles=t.angles[i], parent=t.mapping.faces[i], role=kind(angles);
      const site=f.sites.findIndex(s=>s.face===parent);
      const source=site<0?'Template face '+parent:'Rectangle '+siteNames[site];
      return {v,angles,role,color:colors[role],source,parent};
    });
    return {vertices:t.vertices,faces,viewDirection:t.viewDirection,opened:[],tips:[]};
  }
  // Prefix filtering avoids presenting alternate markings of the same map.
  function choices(t,i) {
    const earlier=t.pattern.slice(0,i);
    return Object.keys(states).flatMap(value=>{
      const options=batch(form(t)).filter(x=>x.pattern.startsWith(earlier+value));
      if(!options.length)return [];
      const target=options.find(x=>x.pattern.slice(i+1)===t.pattern.slice(i+1))||options[0];
      return [{value,title:states[value],target}];
    });
  }
  function record(t) {
    const f=form(t);
    return {type:t.n,graph:graph(t),shape:t.shape,name:t.name,pass:t.sector,mapId:t.id,
      template:f,pattern:t.pattern,states,siteOrder:siteNames.slice(0,t.pattern.length),
      ridgeRule:'X joins the faces across sides 0 and 2. Y joins the faces across sides 1 and 3.',
      equivalentPatterns:t.equivalent,tipVertices:Object.fromEntries(t.mapping.tips.map((v,i)=>[f.labels[i],v])),
      siteVertices:Object.fromEntries(t.mapping.sites.map((v,i)=>[siteNames[i],v])),
      angleConvention:'180 - 360/k degrees',vertices:t.vertices,
      faces:t.faces.map((v,i)=>({v,angles:t.angles[i],templateFace:t.mapping.faces[i]}))};
  }
  return {types,templates,graphs,siteNames,states,graph,form,group,batch,colors,kind,model,choices,record};
})();

(()=>{
  'use strict';
  const {$,icon,plur,chooser,field,modal,setNumber,bindNavigation}=AtlasUI;
  const {types,templates,graphs,siteNames,states,graph,form,group,batch,colors,kind,model,choices,record}=CycleIndex;
  const titles=['Four parallelograms','Three rectangle sites','Four required tips','Rectangles by pentagons',
    'Rectangles by trapezoids','Octagonal base','Octagon · trapezoid joins',
    'Octagon · pentagon joins','Eight tips','Three capped walls','Sideways extension','Two square pyramids'];
  const title=f=>titles[f.number-1];
  const diff=(a,b)=>a.map((x,i)=>x-b[i]);
  const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
  const unit=p=>p.map(x=>x/Math.hypot(...p));
  const cross=([x,y,z],[a,b,c])=>[y*c-z*b,z*a-x*c,x*b-y*a];
  const mean=ps=>ps[0].map((_,i)=>ps.reduce((a,p)=>a+p[i],0)/ps.length);
  const round=x=>Math.round(100*x)/100;
  const at=(p,q,t)=>p.map((v,i)=>round(v+t*(q[i]-v)));
  const line=(a,b,attrs='')=>'<path d="M'+a+' L'+b+'" '+attrs+'/>';
  const circle=([x,y],r,fill)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+fill+'"/>';
  const letter=([x,y],s)=>'<text x="'+x+'" y="'+y+'">'+s+'</text>';
  const typeWord=t=>t.pattern.split('').join(' · ')||'Fixed';
  let current,solid,mode='model';
  function graphIcon(f,big=false) {
    const n=f.labels.length;
    const reg=(m,r,a)=>Array.from({length:m},(_,i)=>{
      const b=a+i*2*Math.PI/m;
      return [round(50+r*Math.cos(b)),round(50+r*Math.sin(b))];
    });
    const xy=f.shape<20?reg(n,39,-Math.PI/2+(n===4?Math.PI/4:0)):
      f.shape===22?reg(4,50,-Math.PI/4).concat(reg(4,22,-Math.PI/2)):
        [[11,83],[89,83],[50,7],[36,65],[64,65],[50,37]];
    const gap=f.shape===21?line(xy[2],xy[5],'stroke="#b5c5cd" stroke-dasharray="5 6"'):'';
    return '<svg class="network" viewBox="0 0 100 100" aria-hidden="true">'+
      gap+f.edges.map(([i,j])=>line(xy[i],xy[j])).join('')+
      xy.map((p,i)=>circle(p,big?9:7.2,big?'#e0faf3':'#4ec3a7')+(big?letter(p,f.labels[i]):'')).join('')+'</svg>';
  }
  const visible=templates.filter(f=>batch(f).length);
  function rows(){
    if(FaceFilter.active)$('browse').innerHTML=icon('gallery')+plur(visible.length,'matching template');
    $('graphRows').innerHTML=graphs.map((name,i)=>{
      const forms=group({shape:18+i}),f=forms[0];
      if(!f)return '';
      const count=forms.reduce((s,f)=>s+batch(f).length,0);
      return '<tr data-shape="'+f.shape+'"><th scope="row"><button data-first="'+batch(f)[0].n+'">'+graphIcon(f)+name+'</button></th>'+
        '<td><button data-first="'+batch(f)[0].n+'" aria-label="'+name+', '+plur(forms.length,'template')+'">'+forms.length+'</button></td>'+
        '<td><button data-first="'+batch(f)[0].n+'" aria-label="'+name+', '+plur(count,'type')+'">'+count+'</button></td></tr>';
    }).join('');
    for(const b of $('graphRows').querySelectorAll('button'))b.onclick=()=>show(types[b.dataset.first-1]);
  }
  // Fill a planar drawing of the full template. The outside face is a rim.
  const inks={cap:'#79d3be',site:'#ffcc80',rect:'#99c1eb',mixed:'#d8ebf6',tri:'#f4faff',oct:'#cdbbeb',dot:'#be4961'};
  function drawing(f,t=null,large=false) {
    const pts=f.xy.map(p=>p.map(x=>round(600*x)));
    let shapes='',marks='',letters='';
    for(const j of [f.outer,...f.faces.map((_,i)=>i).filter(i=>i!==f.outer)]){
      const [ids,w]=f.faces[j],ring=ids.map(i=>pts[i]),outer=j===f.outer;
      const node=f.nodes.indexOf(j),site=f.sites.findIndex(s=>s.face===j);
      const layer=node>=0?'cap':site>=0?'site':w[0]===4?'rect':w[0]===8?'oct':w.length===3?'tri':'mixed';
      const center=mean(ring);
      const polygon=outer?ring.map(p=>at(center,p,1.13)):ring;
      const p=outer?[center[0],Math.min(...ring.map(q=>q[1]))-20]:center;
      const state=site>=0&&t?t.pattern[site]:null;
      let hint='Template face '+j+' · '+w.join(' ');
      if(node>=0)hint='Pentagon '+f.labels[node]+' becomes a fivefold tip';
      if(site>=0)hint='Site '+siteNames[site]+(outer?' on the outside':'')+' · '+states[state]+'. Select to compare patterns.';
      const attr=large?' data-hint="'+hint+'"'+(site>=0?' data-site="'+site+'" tabindex="0" role="button" aria-label="'+hint+'"':''):'';
      shapes+='<g'+attr+'><polygon fill="'+inks[layer]+'" points="'+polygon.join(' ')+'"/></g>';
      if(node>=0||site>=0){
        const text=node>=0?f.labels[node]:siteNames[site];
        if(outer)letters+=circle(p,24,inks.site);
        letters+=letter(p,text);
      }
      if(large&&layer==='mixed')for(const [k,label] of w.entries())if(label===3)
        marks+=circle(at(ring[k],center,.23),4,'#557792');
      if(state==='X'||state==='Y'){
        const verts=f.sites[site].vertices.map(i=>pts[i]),a=state==='X'?0:1;
        for(const k of [a,a+2]){
          const u=verts[k],v=verts[(k+1)%4];
          marks+=line(at(u,v,.08),at(u,v,.92),'stroke="#a95100" stroke-width="8"');
        }
      }
    }
    marks+=f.points.map(v=>circle(pts[v],large?9:13,inks.dot)).join('');
    return shapes+'<g pointer-events="none">'+marks+letters+'</g>';
  }
  const diagram=(f,t)=>'<svg class="diagram" viewBox="-58 -64 716 728" aria-hidden="true">'+drawing(f,t)+'</svg>';
  function badges(t){
    return [...t.pattern].map(state=>'<b class="code '+state+'" title="'+states[state]+'">'+state+'</b>').join('')||'Fixed';
  }
  function map(){
    const t=current,f=form(t), svg=$('graph');
    const lead='Template '+f.number+' · '+title(f)+(t.pattern?' · '+[...t.pattern].map((s,i)=>siteNames[i]+' = '+s).join(' · '):'');
    svg.setAttribute('aria-label',lead);
    svg.innerHTML=drawing(f,t,true);
    $('mapHint').textContent=lead;
    for(const g of svg.querySelectorAll('[data-hint]')){
      g.onmouseenter=g.onfocus=()=>{$('mapHint').textContent=g.dataset.hint;};
      g.onmouseleave=g.onblur=()=>{$('mapHint').textContent=lead;};
      if(!g.hasAttribute('role'))continue;
      g.onclick=()=>siteOptions(+g.dataset.site);
      g.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();g.onclick();}};
    }
  }
  // Use the same viewing direction and winding as the full-sized model.
  function preview(t,back=false){
    const eye=unit(t.viewDirection.map(x=>back?-x:x)),right=unit(cross([0,0,1],eye)),up=cross(eye,right);
    const xy=t.vertices.map(p=>[dot(p,right),-dot(p,up)]);
    const lo=[0,1].map(i=>Math.min(...xy.map(p=>p[i])));
    const hi=[0,1].map(i=>Math.max(...xy.map(p=>p[i])));
    const scale=90/Math.max(...diff(hi,lo)),mid=mean([lo,hi]);
    const points=xy.map(p=>diff(p,mid).map(x=>round(50+x*scale)));
    return '<svg class="preview" viewBox="0 0 100 100" aria-hidden="true">'+t.faces.map((v,i)=>{
      const [a,b,c]=v.map(j=>t.vertices[j]);
      const normal=unit(cross(diff(b,a),diff(c,a)));
      if(dot(normal,eye)<1e-8)return '';
      const color=colors[kind(t.angles[i])];
      const light=.78+dot(up,normal)*.15-dot(right,normal)*.1+dot(eye,normal)*.12;
      const fill=color.slice(1).match(/../g).map(s=>Math.min(255,Math.round(parseInt(s,16)*light)));
      return '<polygon points="'+v.map(j=>points[j]).join(' ')+'" fill="rgb('+fill.join(',')+')"/>';
    }).join('')+'</svg>';
  }
  function card(t,caption=''){
    return '<button data-type="'+t.n+'" aria-pressed="'+(current===t)+'" aria-label="Type '+t.n+', '+(t.name||typeWord(t))+'">'+
      '<span class="both">'+preview(t)+preview(t,true)+'</span><span>Type '+t.n+'</span><span class="chips">'+badges(t)+'</span>'+(caption?'<small>'+caption+'</small>':'')+'</button>';
  }
  function activate(area){
    for(const b of area.querySelectorAll('[data-type]'))b.onclick=()=>{
      if($('dialog').open)$('dialog').close();
      if(mode!=='tiles')mode='model';
      show(types[b.dataset.type-1]);
      $('workspace').scrollIntoView({block:'nearest'});
    };
  }
  function compare(){
    const area=$('gallery');
    area.innerHTML='<h2>'+graph(current)+'</h2>'+group(current).map(f=>
      '<h3>Template '+f.number+' · '+title(f)+' <small>'+plur(batch(f).length,'type')+'</small></h3>'+
      '<div class="cards">'+batch(f).map(t=>card(t)).join('')+'</div>').join('');
    activate(area);
    const b=area.querySelector('[aria-pressed=true]');
    if(b){
      const box=b.getBoundingClientRect(),frame=$('mapbox').getBoundingClientRect();
      if(box.bottom>frame.bottom||box.top<frame.top)$('mapbox').scrollTop+=box.top-frame.top-45;
    }
  }
  function browse(){
    modal(FaceFilter.active?plur(visible.length,'matching template'):'The 12 templates','<div class="cards forms">'+visible.map(f=>
      '<button data-type="'+(form(current)===f?current.n:batch(f)[0].n)+'" aria-pressed="'+(form(current)===f)+'">'+
      diagram(f)+'<strong>Template '+f.number+' · '+plur(batch(f).length,'type')+'</strong><span>'+title(f)+'</span><small>'+graph(f)+'</small></button>').join('')+'</div>');
    $('dialog').dataset.mode='browse';
    activate($('content'));
  }
  function siteOptions(i){
    const t=current,f=form(t),s=f.sites[i];
    const groups=Object.keys(states).map(k=>{
      const options=batch(f).filter(a=>a.pattern[i]===k);
      if(!options.length)return '';
      return '<h3>'+states[k]+' · '+plur(options.length,'type')+'</h3><div class="cards">'+options.map(x=>card(x)).join('')+'</div>';
    }).join('');
    modal('Rectangle '+siteNames[i]+' · Template '+f.number,
      '<p>Corner order '+s.around.split('').map(c=>c==='-'?'·':c).join(' ')+' in the template. A dot marks a corner without a pentagon. Choose a complete pattern below.</p>'+groups);
    $('dialog').dataset.mode='browse';
    activate($('content'));
  }
  function fields(){
    const t=current,f=form(t);
    for(const row of $('graphRows').rows){
      const active=+row.dataset.shape===t.shape;
      row.cells[0].classList.toggle('active',active);
      for(const b of row.querySelectorAll('button'))b.setAttribute('aria-pressed',active);
    }
    $('selectors').replaceChildren();
    chooser(field('','Template'),'Choose template',group(t).map(q=>({value:q.number,
      title:q.number+' · '+title(q)})),f.number,v=>show(batch(templates[+v-1])[0]));
    const seq=batch(f),idx=seq.indexOf(t);
    const target=field('','Pattern');
    chooser(target,'Choose pattern',seq.map((x,i)=>({value:x.n,title:(i+1)+' of '+seq.length+(x.pattern?'  ·  '+typeWord(x):'')})),t.n,v=>show(types[+v-1]));
    if(seq.length>1){
      for(const [name,dir] of [['left',-1],['right',1]]){
        const b=document.createElement('button');
        b.className='square bordered';
        b.setAttribute('aria-label',(dir<0?'Previous':'Next')+' pattern');
        b.innerHTML=icon(name);
        b.disabled=!seq[idx+dir];
        b.onclick=()=>show(seq[idx+dir]);
        target.append(b);
      }
    }
    $('mini').innerHTML=diagram(f,t);
    $('siteList').innerHTML=t.pattern?'<p>Rectangle sites</p>':'<strong>Fixed template</strong><p>All eight pentagons become tips. Both rectangles remain.</p>';
    for(const [i,state] of [...t.pattern].entries()){
      const options=choices(t,i),row=document.createElement('div');
      row.className='site';
      row.innerHTML='<button class="siteLabel" title="See all patterns at this site" aria-label="Compare patterns at '+siteNames[i]+'">'+
        siteNames[i]+'</button><b class="code '+state+'">'+state+'</b><div class="choices"></div>';
      row.firstChild.onclick=()=>siteOptions(i);
      $('siteList').append(row);
      chooser(row.lastChild,'Rectangle '+siteNames[i],options,state,v=>show(options.find(q=>q.value===v).target));
    }
  }
  // Label the visible fivefold tips and the actual image of each rectangle.
  function labelSites(ctx,project,eye,front){
    if(!front||$('labels').getAttribute('aria-pressed')!=='true')return;
    const t=current,f=form(t),visible=solid.faces.filter(face=>dot(face.normal,eye)>1e-7);
    const marker=(indices,label,fill)=>{
      if(!visible.some(face=>indices.every(v=>face.v.includes(v))))return;
      const ps=indices.map(i=>project(t.vertices[i]));
      if(indices.length===2){
        ctx.beginPath();ctx.moveTo(...ps[0]);ctx.lineTo(...ps[1]);ctx.strokeStyle='#b85710';ctx.lineWidth=4;ctx.stroke();
      }
      const [x,y]=mean(ps);
      ctx.beginPath();ctx.arc(x,y,12,0,Math.PI*2);ctx.fillStyle=fill;ctx.fill();
      ctx.lineWidth=1.4;ctx.strokeStyle='#254965';ctx.stroke();
      ctx.fillStyle='#143149';ctx.fillText(label,x,y);
    };
    ctx.save();ctx.textAlign='center';ctx.textBaseline='middle';ctx.font='bold 14px "DM Sans", sans-serif';
    ctx.lineCap='round';ctx.strokeStyle='#126d63';ctx.lineWidth=3.2;
    for(const [a,b] of f.edges){
      const u=t.mapping.tips[a],v=t.mapping.tips[b];
      if(!visible.some(face=>face.v.includes(u)&&face.v.includes(v)))continue;
      ctx.beginPath();ctx.moveTo(...project(t.vertices[u]));ctx.lineTo(...project(t.vertices[v]));ctx.stroke();
    }
    t.mapping.tips.forEach((v,i)=>marker([v],f.labels[i],'#adf3df'));
    t.mapping.sites.forEach((v,i)=>marker(v,siteNames[i],'#ffd797'));
    ctx.restore();
  }
  function legend(_,isMap,palette,swatch){
    if(mode==='compare')return 'Two opposite views per type · Select a pair to open the model';
    if(isMap){
      return [swatch('Pentagon',inks.cap),...(current.pattern?[swatch('Site',inks.site)]:[]),
        ...(form(current).faces.some(([,w],i)=>w[0]===4&&!form(current).sites.some(s=>s.face===i))?[swatch('Fixed rectangle',inks.rect)]:[]),
        swatch('Contact',inks.dot,'tip'),...(/[XY]/.test(current.pattern)?[swatch('Ridge sides','#a95100','line')]:[])].join('');
    }
    return Object.entries(colors).filter(([k])=>solid.faces.some(f=>f.role===k)).map(([k,c])=>
      '<button data-role="'+k+'" title="Inspect a '+k.toLowerCase()+'">'+swatch(k,c)+'</button>').join('');
  }
  function switchMode(m){
    mode=m;
    const compare=m==='compare',plan=m==='map';
    $('gallery').hidden=!compare;
    $('templateView').hidden=!plan;
    $('mapbox').classList.toggle('compare',compare);
    $('bodyName').hidden=compare||plan||!current.name;
    $('bodyName').textContent=current.name||'';
    View.switchTo(plan||compare,m==='tiles');
    $('map').setAttribute('aria-pressed',plan);
    $('compare').setAttribute('aria-pressed',compare);
    for(const b of $('legend').querySelectorAll('[data-role]'))b.onclick=()=>View.inspect(solid.faces.find(f=>f.role===b.dataset.role));
  }
  function show(t){
    if(!FaceFilter.allow(t.n))return;
    current=t;
    solid=model(t);
    fields();
    const n=t.n;
    history.replaceState(null,'','#type-'+n);
    $('prev').disabled=n===1;
    $('next').disabled=n===types.length;
    $('type-input').innerHTML='<label class="count-input">Type <input aria-label="Type number"> of '+types.length+'</label>';
    setNumber($('type-input').querySelector('input'),n,types.length,v=>show(types[v-1]));
    const v=t.vertices.length,f=t.faces.length;
    $('stats').innerHTML=[[v,'vertices'],[v+f-2,'edges'],[f,'faces']].map(([q,l])=>'<span><strong>'+q+'</strong> '+l+'</span>').join('');
    $('solid').setAttribute('aria-label','Type '+n+' · '+(t.name||graph(t))+' · Template '+t.template+' · '+typeWord(t));
    View.show({contactMap:{describe:x=>x.source,legend,draw:()=>mode==='compare'?compare():map(),frames:labelSites}},solid);
    switchMode(mode);
    View.reset();FaceFilter.pager();
  }
  function explain(){
    const t=current,f=form(t);
    const rule={
      1:'The four parallelograms belong to the template. Once the pentagons become tips, the finished solid has triangles and at least one rectangle. P can stay flat, leaving four trapezoids, or shrink to a point, giving the gyroelongated square pyramid.',
      2:'P is central. Q and R flank opposite sides and are interchangeable. If P is F or Y, the pair QR may be FF, TF, XF, YF, TT, XX or YY. If P is T or X, the only pairs are FF, XF or XX. This gives 2 × 7 + 2 × 3 = 20 distinct patterns.',
      3:'All four marked rectangles must become tips. The only pattern TTTT gives the snub disphenoid.',
      4:'The four outer rectangles meet mixed pentagons along edges. At P the two ridge directions are equivalent by symmetry. Face, tip and ridge give three distinct types.',
      5:'The four outer rectangles meet trapezoids along edges. P can remain a face or shrink to a point.',
      6:'The alternating belt of mixed pentagons and trapezoids reaches the octagon directly. P admits a face, a tip or a ridge. The two ridge directions are equivalent.',
      7:'The octagonal belt has four rectangles adjacent to trapezoids on the inner ring. P admits a face, a tip or a ridge. The two ridge directions are equivalent.',
      8:'The octagonal belt has four rectangles adjacent to mixed pentagons on the inner ring. P admits a face, a tip or a ridge. The two ridge directions are equivalent.',
      9:'All eight pentagons become tips. The two rectangles stay in place. This gives the snub square antiprism.',
      10:'Start with an equilateral triangular prism of side b and height h. On each wall move a centered (b − d) × (h − d) rectangle out by d/√2 and join corresponding corners. For 0 < d < min(b, h) the end stays flat. At d = min(b, h) it becomes a point if b = h, a horizontal ridge if b > h or a vertical ridge if b < h.</p><p>The three walls are interchangeable. With 0, 1 or 2 flat ends, all other ends share one of T, X or Y. With 3 flat ends there is just one choice, giving 3 × 3 + 1 = 10.',
      11:'Start with a gyroelongated square dipyramid. Optionally cut off its upper tip halfway up, parallel to the upper square. Translate a copy one unit along a side of that square and take the convex hull of both copies. The sweep adds two rectangles. The cut gives a third rectangle. In the graph, the missing lateral edge is CF.',
      12:'Cap both bases of a regular square antiprism with equilateral-sided square pyramids. Cut off zero, one or two apexes halfway up, parallel to the bases. The two ends are interchangeable, so FF, TF and TT give all three types.'
    };
    const sites=f.sites.map((s,i)=>'<tr><td>'+siteNames[i]+'</td><td>'+s.around.split('').join(' ')+'</td><td>'+s.sides.join(' · ')+'</td><td>'+states[t.pattern[i]]+'</td></tr>').join('');
    const marks={F:'<rect x="28" y="14" width="34" height="26" fill="#ffcd82"/>',
      T:circle([45,27],4,'#e48528'),X:line([24,27],[66,27],'stroke="#a95100" stroke-width="4"'),
      Y:line([45,11],[45,43],'stroke="#a95100" stroke-width="4"')};
    function cap(k){
      const points={F:[[28,14],[62,14],[62,40],[28,40]],T:Array(4).fill([45,27]),
        X:[[24,27],[66,27],[66,27],[24,27]],Y:[[45,11],[45,11],[45,43],[45,43]]};
      return '<svg viewBox="0 0 90 54" aria-hidden="true"><rect x="3" y="3" width="84" height="48" fill="#dfedf8"/>'+
        [[3,3],[87,3],[87,51],[3,51]].map((a,i)=>line(a,points[k][i])).join('')+marks[k]+'</svg>';
    }
    modal('Template '+f.number+' · '+title(f),
      '<div class="pair">'+graphIcon(f,true)+diagram(f,t)+'</div><h3>'+graph(t)+' · '+plur(batch(f).length,FaceFilter.active?'matching type':'type')+'</h3><p>'+rule[f.number]+'</p>'+
      '<h3>From template to body</h3><p>Restore each green pentagon to a fivefold tip. Each red contact becomes an edge joining the corresponding tips. The Labels button traces those edges in green on the solid. The rim represents the outside face. Small blue dots on the enlarged diagram mark 60° corners of mixed faces.</p>'+
      (sites?'<p>Read the marked rectangles in letter order. F keeps a face. T brings its four neighbors to a common tip. X or Y splits that tip into the endpoints of a ridge. The highlighted sides show which neighbors share it.</p>'+
      '<div class="rules">'+Object.entries(states).map(([k,name])=>'<div>'+cap(k)+'<span><b class="code '+k+'">'+k+'</b>'+name+'</span></div>').join('')+'</div>'+
      '<table class="siteTable"><thead><tr><th>Site</th><th>Corners</th><th>Neighbors</th><th>Choice</th></tr></thead><tbody>'+sites+'</tbody></table>'+
      '<p>The small diagrams start at the top left and run clockwise. On the template use the corner order in the table. A dash marks a corner without a pentagon. Neighbors are template face numbers in side order. For X the first and third share the ridge. For Y the second and fourth share it.</p>':'')+
      '<p>The census retains one representative per symmetry class. Each letter menu follows the choices above it. Compare shows the full list.</p>');
  }
  function details(){
    const t=current,f=form(t);
    const items=[['Graph',graph(t)],['Template',f.number+' · '+title(f)],['Pattern',typeWord(t)],
      ...[...t.pattern].map((s,i)=>['Site '+siteNames[i],states[s]+' · '+(s==='T'?'vertex ':'vertices ')+t.mapping.sites[i].join(', ')]),
      ['Fivefold tips',t.mapping.tips.map((v,i)=>f.labels[i]+' = '+v).join(', ')],
      ['Graph edges',f.edges.map(([a,b])=>f.labels[a]+f.labels[b]).join(' ')],
      ['Equivalent patterns',t.equivalent.join(', ')||'Fixed'],['First pass',t.sector],['Map ID',t.id],['Template ID',f.id]];
    modal('Type '+t.n+' of 53',(t.name?'<p><strong>'+t.name+'</strong></p>':'')+
      '<dl class="properties">'+items.map(([k,v])=>'<dt>'+k+'</dt><dd>'+v+'</dd>').join('')+'</dl>'+
      '<div class="downloads"><button class="bordered" id="saveType">'+icon('download')+'Type JSON</button><a href="cycles.csv" download>All 53 types (CSV)</a></div>');
    $('saveType').onclick=()=>{
      const a=document.createElement('a');
      a.download='cycles-type-'+t.n+'.json';
      a.href=URL.createObjectURL(new Blob([JSON.stringify(record(t),null,2)],{type:'application/json'}));
      a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1500);
    };
  }
  rows();
  for(const m of ['model','tiles','map','compare'])$(m).onclick=()=>switchMode(m);
  $('mini').onclick=()=>{switchMode('map');$('workspace').scrollIntoView({block:'nearest'});};
  $('prev').onclick=()=>show(types[current.n-2]);
  $('next').onclick=()=>show(types[current.n]);
  $('random').onclick=()=>show(types[(current.n+Math.floor(Math.random()*(types.length-1)))%types.length]);
  $('browse').onclick=browse;
  $('explain').onclick=explain;
  $('details').onclick=details;
  bindNavigation(()=>{mode='model';show(types[FaceFilter.nth(1)-1]);},hash=>{
    const m=hash.match(/^#type-([1-9]\d*)$/);
    if(!m||!types[+m[1]-1])return false;
    show(types[+m[1]-1]);return true;
  });
})();
