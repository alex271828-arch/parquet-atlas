// Measurements use the actual vertices of the displayed realization. The
// inspector never changes their order or introduces extra model vertices.
const FaceInspector=(()=>{
  'use strict';
  const sub=(a,b)=>a.map((x,i)=>x-b[i]);
  const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
  const length=v=>Math.hypot(...v);
  const unit=v=>v.map(x=>x/length(v));
  const turn=(p,q)=>Math.acos(Math.min(1,Math.max(-1,dot(p,q))));
  const rot=(v,i)=>v.slice(i).concat(v.slice(0,i));
  const same=(a,b)=>Math.abs(a-b)<1e-8*Math.max(a,b);
  const fmt=x=>String(Number(x.toFixed(5)));
  const measured=new WeakMap();
  const defaultDepth=.33;
  const tilings=new WeakMap();
  const families={'3366':'Z','3636':'A','36666':'B'};
  function measure(model,face){
    if(measured.has(face))return measured.get(face);
    const n=face.v.length, ps=face.v.map(i=>model.vertices[i]);
    const edges=ps.map((p,i)=>sub(ps[(i+1)%n],p)), dir=edges.map(unit);
    // Decorated dodecahedra have no stored word. The exterior turn
    // between consecutive edge directions is 2π/k.
    const raw=face.angles||dir.map((d,i)=>Math.round(2*Math.PI/turn(dir[(i+n-1)%n],d)));
    const equiangular=raw.every(k=>k===raw[0]);
    let start=0;
    if(!equiangular){
      // Retain the displayed winding so the diagram matches the outward view.
      for(let i=1;i<n;i++) if(rot(raw,i).map(x=>x+100).join('')<rot(raw,start).map(x=>x+100).join(''))start=i;
    }
    const v=rot(face.v,start), k=rot(raw,start), sides=rot(edges.map(length),start);
    const shortest=Math.min(...sides), equal=same(shortest,Math.max(...sides));
    const word=n>=8&&equiangular?k[0]+String(n).split('').map(c=>'⁰¹²³⁴⁵⁶⁷⁸⁹'[+c]).join(''):k.join(!equiangular&&k.some(x=>x>=10)?' · ':'');
    const angles=k.map(a=>180-360/a);
    const family=families[word];
    const polygon=({3:'triangle',4:'quadrilateral',5:'pentagon',6:'hexagon',7:'heptagon',8:'octagon',9:'nonagon',10:'decagon',11:'eleven-gon',12:'dodecagon',16:'hexadecagon',20:'icosagon'})[n]||n+'-gon';
    const name=family==='B'?'Pentagon':family==='Z'?'Isosceles trapezoid':
      family==='A'?(equal?'Rhombus':'Parallelogram'):
      !equiangular?'Mixed '+polygon:
      n===4?(equal?'Square':'Rectangle'):n===3?'Equilateral triangle':
      (equal?'Regular ':'Equiangular ')+polygon;
    const simple=family==='A'&&equal||family==='Z'&&same(sides[1],sides[2]);
    const info={n,v,k,angles,sides,word,name,shortest,equal,equiangular,simple,family,tiles:face.tiles,
      title:name+' '+word,faceIndex:model.faces.indexOf(face)};
    measured.set(face,info);
    return info;
  }

  // Orthonormal coordinates on the actual face plane. Keep the long base
  // of a trapezoid horizontal and the acute corner of a B pentagon at top.
  function layout(model,d){
    const pts=d.v.map(i=>model.vertices[i]);
    const start=d.family==='B'?2:d.n===4&&d.sides[1]>d.sides[0]+1e-8?1:0;
    const u=unit(sub(pts[(start+1)%d.n],pts[start]));
    const w=sub(pts[(start+2)%d.n],pts[start]), h=dot(u,w);
    const v=unit(w.map((x,i)=>x-h*u[i]));
    const project=p=>[dot(p,u),-dot(p,v)];
    const raw=pts.map(project);
    const xs=raw.map(p=>p[0]),ys=raw.map(p=>p[1]);
    const box=[xs,ys].map(a=>[Math.min(...a),Math.max(...a)]);
    const scale=Math.min(...box.map(([lo,hi])=>208/(hi-lo)));
    const fit=p=>p.map((x,j)=>134+scale*(x-(box[j][0]+box[j][1])/2));
    const points=raw.map(fit);
    const labels=points.map((p,i)=>{
      const a=unit(sub(p,points[(i+d.n-1)%d.n])), b=unit(sub(p,points[(i+1)%d.n]));
      const out=unit(a.map((x,j)=>x+b[j]));
      const dist=Math.min(21,15/Math.sin(d.angles[i]*Math.PI/360));
      return p.map((x,j)=>x+out[j]*dist);
    });
    return {points,labels,scale,right:u,tiles:d.tiles?.map(t=>t.map(p=>fit(project(p))))};
  }

  // A cut of depth d along both rays of a 60° corner is equilateral.
  // At a fraction below 1/2 every original edge retains positive length,
  // even between adjacent acute corners. All six remaining angles are 120°.
  function dissect(d,points,fraction=defaultDepth){
    const middle=[], triangles=[], seams=[];
    if(d.equiangular)return {middle:points,triangles,seams};
    if(d.simple){
      const [a,b,c,e]=points;
      if(d.family==='A')return {middle:[],triangles:[[a,b,e],[b,c,e]],seams:[[b,e]]};
      const m=a.map((x,i)=>(x+b[i])/2);
      return {middle:[],triangles:[[a,m,e],[m,c,e],[m,b,c]],seams:[[m,e],[m,c]]};
    }
    points.forEach((p,i)=>{
      if(d.k[i]!==3){middle.push(p);return;}
      const prev=points[(i+d.n-1)%d.n], next=points[(i+1)%d.n];
      const size=fraction*Math.min(length(sub(prev,p)),length(sub(next,p)));
      const [a,b]=[prev,next].map(q=>unit(sub(q,p)).map((x,j)=>p[j]+size*x));
      triangles.push([a,p,b]);seams.push([a,b]);
      middle.push(a,b);
    });
    return {middle,triangles,seams};
  }
  // The triangular cuts are affine combinations within the face plane.
  // The same formulas work in drawing coordinates and on the 3D vertices.
  // Store the pieces on demand, outside the mesh and its exported face cycles.
  function tiling(model,face){
    if(tilings.has(face))return tilings.get(face);
    if(face.tiles){
      const stored={pieces:face.tiles,seams:null};
      tilings.set(face,stored);
      return stored;
    }
    const d=measure(model,face), points=d.v.map(i=>model.vertices[i]);
    const {triangles,middle,seams}=dissect(d,points);
    const pieces=middle.length?[middle,...triangles]:triangles;
    const partition={pieces,seams};
    tilings.set(face,partition);
    return partition;
  }
  const edgeName=(d,i)=>d.v[i]+'–'+d.v[(i+1)%d.n];
  const coords=p=>p.map(x=>x.toFixed(3)).join(',');
  const poly=(points,cls)=>'<polygon class="'+cls+'" points="'+points.map(coords).join(' ')+'"/>';
  const line=([a,b],cls)=>'<path class="'+cls+'" d="M'+coords(a)+'L'+coords(b)+'"/>';
  // A supplied dissection is expressed in the model's own face plane.
  // Use the same tile colors in the face drawing and in the solid.
  const tileColors={3:'#ffcc83',4:'#a7d9f5',5:'#66cfb8',6:'#b6a8ed',
    8:'#67c7dc',10:'#f199c1',12:'#f5a6a4',16:'#ca9ad8',20:'#bdd681'};
  const tileColor=n=>tileColors[n]||'#7ab9db';
  function tileKey(tiles){
    const names={3:'equilateral triangle',4:'rectangle',5:'equiangular pentagon',6:'equiangular hexagon'};
    return Object.keys(names).map(n=>{
      const count=tiles.filter(t=>t.length===+n).length;
      return count?'<span><i class="fi-sample" style="background:'+tileColors[n]+'"></i>'+count+' '+names[n]+(count===1?'':'s')+'</span>':'';
    }).join('');
  }
  function diagram(d,plane,show,fraction){
    const {points,labels}=plane;
    const base=d.equiangular?tileColor(d.n):show&&!plane.tiles?tileColors[6]:tileColors[4];
    let html='<polygon class="fi-base" fill="'+base+'" points="'+points.map(coords).join(' ')+'"/>';
    if(show && plane.tiles){
      for(const t of plane.tiles)html+='<polygon fill="'+tileColor(t.length)+'" stroke="#39556c" stroke-width="1.15" stroke-dasharray="4 3" points="'+t.map(coords).join(' ')+'"/>';
    }else if(show){
      const {triangles,seams}=dissect(d,points,fraction);
      for(const [i,p] of triangles.entries())html+=poly(p,d.simple&&i===1?'fi-alt':'fi-piece');
      for(const pair of seams)html+=line(pair,'fi-seam');
    }
    for(const [i,a] of points.entries()){
      const b=points[(i+1)%d.n], [x,y]=labels[i];
      html+='<g data-edge="'+i+'">'+line([a,b],'fi-edge')+
        '<circle cx="'+a[0]+'" cy="'+a[1]+'" r="3.4"/>'+
        '<text x="'+x+'" y="'+y+'">'+d.v[i]+'</text>'+line([a,b],'fi-hit')+'</g>';
    }
    return html;
  }

  function open(model,face,origin,orient){
    const {$,modal}=AtlasUI;
    const record=model.faces.map(f=>measure(model,f));
    const minBody=Math.min(...record.map(d=>d.shortest));
    const dialog=$('dialog');
    const options=record.map(d=>'<option value="'+d.faceIndex+'">Face '+d.faceIndex+' · '+d.title+' · '+origin(model.faces[d.faceIndex])+'</option>').join('');
    modal('Face details','<div class="fi-origin"><label class="fi-choice"><span id="fiNumber"></span><select aria-label="Inspect another face" id="fiFace">'+options+'</select></label>'+
      '<span id="fiSource"></span><button class="plain" id="fiLook">View in 3D</button></div><div id="fiBody"></div>');
    dialog.dataset.mode='face';
    let unitMode='short', fraction=defaultDepth, show=true;
    function inspect(index){
      const d=record[index], f=model.faces[index], plane=layout(model,d);
      const key=[...new Set(d.k)].map(k=>k+' means '+(180-360/k)+'°').join(', ');
      $('dialog-title').innerHTML=d.name+' <span class="fi-code" title="Angle labels in cyclic order. '+key+'">'+
        (d.family?d.family+' · ':'')+d.word+'</span>';
      $('fiNumber').textContent='Face '+index;
      $('fiFace').value=index;
      $('fiSource').textContent=origin(f);
      $('fiLook').onclick=()=>{dialog.close();orient(f,plane.right);};
      const rows=d.v.map((v,i)=>'<tr data-edge="'+i+'" tabindex="0"><td>'+edgeName(d,i)+'</td><td class="fi-len"></td><td>'+d.angles[i]+'°</td></tr>').join('');
      const cutCount=d.simple?(d.family==='A'?2:3):d.k.filter(k=>k===3).length;
      const pieces=d.tiles?tileKey(d.tiles):'<span><i class="fi-sample"></i>'+cutCount+' equilateral triangle'+(cutCount===1?'':'s')+'</span>'+
        (d.simple?'':'<span><i class="fi-sample" style="background:'+tileColors[6]+'"></i>1 equiangular hexagon</span>');
      const tile=d.equiangular?
        '<div class="fi-single"><strong>One equiangular tile</strong><p>All '+d.n+' angles are '+d.angles[0]+'°. '+
        (d.equal?'All sides have the same length.':'The side lengths vary.')+'</p></div>':
        '<section class="fi-tiles"><div class="fi-heading"><strong>One possible dissection</strong>'+
        '<label><input id="fiShow" type="checkbox" '+(show?'checked':'')+'>Show</label></div>'+
        '<div class="fi-key">'+pieces+'</div>'+
        (d.tiles?'<p>Dashed lines separate the tiles within this face.</p>':d.simple?'<p>'+(d.family==='A'?'The short diagonal joins the two 120° corners.':'Join the midpoint of the long base to both 120° corners.')+'</p>':
        '<label class="fi-range">Triangle size<input type="range" id="fiDepth" min="10" max="48" value="'+Math.round(100*fraction)+'" step="1">'+
        '<output for="fiDepth" id="fiPercent"></output></label><p>Measured along both sides of each 60° corner as a fraction of the shorter side.</p>')+'</section>';
      $('fiBody').innerHTML='<div class="fi-main"><svg viewBox="0 0 268 268" id="fiDrawing" role="img" aria-label="Face drawn to scale with vertex numbers"></svg>'+
        '<div class="fi-scroll"><table aria-label="Side lengths and angles at their first vertices"><thead><tr><th>Side</th><th>Length</th><th>Start ∠</th></tr></thead><tbody>'+rows+'</tbody></table></div></div>'+
        '<div class="fi-units"><label for="fiScale">Lengths in this model</label><div class="select"><select id="fiScale">'+
        '<option value="short">Shortest side = 1</option><option value="body">Shortest body edge = 1</option><option value="raw">Model units</option>'+
        d.v.map((_,i)=>'<option value="'+i+'">Side '+edgeName(d,i)+' = 1</option>').join('')+'</select></div></div>'+
        '<p class="fi-note">Select a side in the drawing or table to set its length to 1. Each angle is at the first vertex of its side. Vertex numbers match Type data.</p>'+tile;
      const scale=$('fiScale'), svg=$('fiDrawing'), table=$('fiBody').querySelector('tbody');
      scale.value=unitMode;
      function lengths(){
        const mode=scale.value, base=mode==='short'?d.shortest:mode==='body'?minBody:mode==='raw'?1:d.sides[+mode];
        if(isNaN(+mode))unitMode=mode;
        for(const [i,entry] of [...table.rows].entries()){
          const cell=entry.querySelector('.fi-len');
          cell.textContent=fmt(d.sides[i]/base);
          cell.title='Model length '+Number(d.sides[i].toPrecision(10));
          entry.classList.toggle('fi-unit',String(i)===mode);
        }
      }
      scale.onchange=lengths;
      function highlight(i){
        for(const el of $('fiBody').querySelectorAll('[data-edge]'))el.classList.toggle('fi-active',el.dataset.edge===i);
      }
      function bind(parent){
        for(const el of parent.querySelectorAll('[data-edge]')){
          el.onmouseenter=el.onfocus=()=>highlight(el.dataset.edge);
          el.onmouseleave=el.onblur=()=>highlight(null);
          el.onclick=()=>{scale.value=el.dataset.edge;lengths();highlight(el.dataset.edge);};
          el.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();el.onclick();}};
          if(parent===table)el.title='Use side '+edgeName(d,+el.dataset.edge)+' as the unit of length';
        }
      }
      function draw(){
        svg.innerHTML=diagram(d,plane,show,fraction);
        bind(svg);
        if($('fiDepth')){
          $('fiDepth').disabled=!show;
          $('fiPercent').textContent=Math.round(fraction*100)+'%';
        }
      }
      if($('fiShow'))$('fiShow').onchange=e=>{show=e.target.checked;draw();};
      if($('fiDepth'))$('fiDepth').oninput=e=>{fraction=+e.target.value/100;draw();};
      lengths();bind(table);draw();
    }
    inspect(model.faces.indexOf(face));
    $('fiFace').onchange=e=>inspect(+e.target.value);
  }
  return {measure,layout,dissect,tiling,open,tileColors,tileColor};
})();
