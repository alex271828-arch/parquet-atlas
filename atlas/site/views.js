// Orthographic view. Convexity lets us draw just the outward-facing polygons.
const View = (() => {
  const get = id => document.getElementById(id);
  const canvas = get('solid'), ctx = canvas.getContext('2d');
  const colors = {
    rectangle: ['Bevel', '#e77d81'],
    panel: ['Panels', '#72b9e5'], collapse: ['Collapsed', '#44c5ac'],
    vertex: ['Corners', '#dcebf3'], bevel: ['Bevels', '#ffae52'],
    seat: ['Cupolas', '#b09af1'], center: ['Centers', '#f68892'],
    upper: ['Upper', '#71bbed'], lower: ['Lower', '#58d1b5'],
    facet: ['Cap facets', '#dcebf5'], join: ['Join', '#b9a2f5']
  };
  const dot = (a,b) => a.reduce((s,x,j) => s + x*b[j], 0);
  const cross = (a,b) => [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]];
  const diff = (a,b) => a.map((x,i) => x-b[i]);
  const unit = p => p.map(x => x/Math.hypot(...p));
  const mix = (a,b,t) => a.map((x,i) => x*Math.cos(t)+b[i]*Math.sin(t));
  const name = i => String.fromCharCode(65+i);
  const edgeName = e => host.edges[e].map(name).join('');
  let eye, right, up, model, recipe, radius, zoom = 1, labels = false, paths = [], isMap = false;
  let onEdge, onPanel, contacts, tiled = false;
  let openings = [], highlighted = null;
  function aim(direction, tilt = 0) {
    eye = unit(direction);
    const vertical = Math.abs(eye[2]) > .9999 ? [0,1,0] : [0,0,1];
    right = unit(cross(vertical,eye));
    right = mix(right,cross(eye,right),tilt);
    up = cross(eye,right);
    draw();
  }

  function turn(dx,dy) {
    eye = mix(eye,right,-dx);
    right = unit(cross(up,eye));
    eye = unit(mix(eye,up,dy));
    up = cross(eye,right);
    draw();
  }
  function focusBevel(site) {
    const face=model?.faces.find(f=>f.bevel===site);
    if (face) aim(face.normal);
  }
  function focusOpening(site) {
    const edge=model?.opened?.find(e=>e.site===site);
    if (!edge) return;
    const faces=model.faces.filter(f=>edge.v.every(i=>f.v.includes(i)));
    if (faces.length===2) {
      zoom=1;
      aim(faces[0].normal.map((v,i)=>v+faces[1].normal[i]));
    }
  }
  function reset() {
    zoom = 1;
    if (model?.viewDirection) aim(model.viewDirection,model.viewTilt);
    else if (model?.splitTips) {
      const normals=model.faces.filter(f=>f.bevel!=null).map(f=>f.normal);
      const a=normals[0], b=normals.find(n=>n!==a && dot(a,n)>-.23) || a;
      const [x,y,z]=a.map((t,i)=>t+b[i]);
      aim([x-.16*y,y+.16*x,z*.46],-.14);
    } else if (document.body.classList.contains('rotundas')) aim([-.68,-.72,.27],-.15);
    else if (document.body.classList.contains('icosahedron')) aim([.91,.09,-.38],-.22);
    else aim([.73,.43,.63],-.29);
  }
  function magnify(factor) {
    zoom = Math.min(3.5,Math.max(.45,zoom*factor));
    draw();
  }
  const swatch = (label,color,style='') =>
    '<span><i class="swatch '+style+'" style="background:'+color+'"></i>'+label+'</span>';

  const tileNames = {3:'triangle',4:'rectangle',5:'pentagon',6:'hexagon',8:'octagon',
    10:'decagon',12:'dodecagon',16:'hexadecagon',20:'icosagon'};
  function tileInventory(faces) {
    const counts = {};
    for (const face of faces) {
      for (const p of FaceInspector.tiling(model,face).pieces) counts[p.length]=(counts[p.length]||0)+1;
    }
    return Object.entries(counts).map(([n,count])=>({
      color:FaceInspector.tileColor(n), label:count+' '+(contacts?.tileNames?.[n]||tileNames[n]||n+'-gon')+(count===1?'':'s')
    }));
  }
  function drawLegend() {
    const legend=get('legend');
    legend.setAttribute('aria-label',tiled?'Tiles on the whole body':'Construction colors');
    if (tiled && model.overview) {
      legend.innerHTML=contacts.tileLegend(swatch);
      return;
    }
    if (tiled) {
      const items=tileInventory(model.faces).map(({color,label})=>swatch(label,color));
      if (model.tips?.length) items.push(swatch(contacts.tipLabel||'Restored tip',contacts.tipColor,'tip'));
      if (model.opened?.length) items.push(swatch('Open · click to close','#ed801c','line'));
      legend.innerHTML=items.join('');
      return;
    }
    if (contacts) {
      get('legend').innerHTML = contacts.legend(recipe, isMap, colors, swatch);
      return;
    }
    const roles = new Set(model.faces.map(f => f.kind));
    const keys = Object.keys(colors).filter(k => roles.has(k));
    if (isMap && !recipe.bare) {
      get('legend').innerHTML = [
        swatch('Panel',colors.panel[1]), swatch('Collapsed',colors.collapse[1]),
        ...(recipe.U.length ? [swatch('Seat',colors.seat[1])] : []),
        ...(recipe.M.length ? [swatch('Center',colors.center[1])] : []),
        ...(recipe.free.length ? [swatch('Free','#869fb0','line'),swatch('Beveled','#ed8e27','line')] : []),
        ...(recipe.forced.length ? [swatch('Required','var(--required-edge,#185c78)','line')] : []),
        ...(recipe.U.length ? [swatch('Blocked','repeating-linear-gradient(90deg,#9e96bb 0 4px,transparent 4px 6px)','line')] : [])
      ].join('');
    } else {
      get('legend').innerHTML = keys.map(k=>swatch(...colors[k])).join('');
    }
  }

  function origin(f) {
    if (contacts) return contacts.describe(f);
    if (f.kind === 'bevel') return 'Bevel '+edgeName(f.edge);
    if (f.kind === 'vertex') return 'Corner facet';
    const p = name(f.panel);
    if (f.kind === 'seat') return (recipe.T.includes(f.panel) ? 'Cut' : 'Whole')+' cupola '+p;
    if (f.kind === 'center') return 'Modified center '+p;
    return (f.kind === 'collapse' ? 'Collapsed panel ' : 'Panel ')+p;
  }
  function shade(color,light) {
    const rgb = [1,3,5].map(i => parseInt(color.slice(i,i+2),16));
    const tint = rgb.map((v,i)=> light > 0 ? v+(255-v)*light : v+(v-[8,34,67][i])*light);
    return 'rgb('+tint.map(Math.round).join(',')+')';
  }

  function mark(ctx,model,front,projected,labels,captions,w,openings,active) {
    ctx.save();
    ctx.lineCap='round';
    for (const {site,a,b} of openings) {
      const hover=site===active;
      ctx.beginPath();
      ctx.moveTo(...a);
      ctx.lineTo(...b);
      if (hover) {
        ctx.strokeStyle='#fff';
        ctx.lineWidth=11;
        ctx.stroke();
      }
      ctx.strokeStyle='#793e12';
      ctx.lineWidth=hover?8:w<500?3.4:4.7;
      ctx.stroke();
      ctx.strokeStyle=hover?'#ffbd49':'#ffa33f';
      ctx.lineWidth=hover?5:w<500?2:3;
      ctx.stroke();
    }
    for (const {v,node:i} of model.tips) {
      if (!front.has(v)) continue;
      const [x,y]=projected[v], r=w<500?4.2:5.2;
      ctx.beginPath();
      ctx.arc(x,y,r,0,Math.PI*2);
      ctx.fillStyle=contacts.tipColor;
      ctx.fill();
      ctx.lineWidth=1.6;
      ctx.strokeStyle=contacts.tipStroke;
      ctx.stroke();
      if (labels) captions.push([contacts.node(i),x,y-21]);
    }
    ctx.restore();
  }
  // Tiles have no hit regions of their own. Keep using the original
  // face for picking, and draw contact markers over the entire surface.
  function drawTiles({pieces,seams},project,tone) {
    ctx.save();
    ctx.lineWidth=1.15;
    ctx.strokeStyle='#233c5db3';
    ctx.setLineDash([4,3]);
    for (const tile of pieces) {
      ctx.beginPath();
      for (const p of tile) ctx.lineTo(...project(p));
      ctx.closePath();
      ctx.fillStyle=shade(FaceInspector.tileColor(tile.length),tone);
      ctx.fill();
      // The stored prism dissections supply individual polygon outlines.
      if (!seams) ctx.stroke();
    }
    // Stroke each generated cut just once. Dashes from opposite directions
    // can otherwise overlap and look like solid edges between adjacent tiles.
    if (seams) {
      ctx.beginPath();
      for (const [a,b] of seams) {
        ctx.moveTo(...project(a));
        ctx.lineTo(...project(b));
      }
      ctx.stroke();
    }
    ctx.restore();
  }
  function draw(active = null) {
    if (!model || isMap) return;
    highlighted = active;
    canvas.style.cursor = active == null ? '' : 'pointer';
    tip.hidden = true;
    openings = [];
    const w = canvas.clientWidth, h = canvas.clientHeight;
    const dpr = Math.min(window.devicePixelRatio || 1, 3);
    if (!w || !h) return;
    if (canvas.width !== Math.round(w*dpr) || canvas.height !== Math.round(h*dpr)) {
      canvas.width = Math.round(w*dpr);
      canvas.height = Math.round(h*dpr);
    }
    ctx.setTransform(dpr,0,0,dpr,0,0);
    ctx.clearRect(0,0,w,h);
    const scale = zoom * Math.min(h * .454, (w-94)*.45) / radius;
    const project = p => [w/2 + scale*dot(p,right), h/2 - scale*dot(p,up)];
    const projected = model.vertices.map(project);
    if(contacts?.frames)contacts.frames(ctx,project,eye,false);
    paths = [];
    const captions = [];
    const front = new Set();
    ctx.lineJoin = 'round';
    ctx.lineWidth = w < 480 ? 1.05 : 1.38;
    ctx.strokeStyle = '#18344b';
    for (const face of model.faces) {
      const normal = face.normal;
      const depth = dot(normal,eye);
      if (depth <= 1e-8) continue;
      const light = -.43*dot(normal,right)+.68*dot(normal,up)+.59*depth;
      const tone = light*.48-.215;
      const points = face.v.map(i=>projected[i]);
      const path = new Path2D();
      for (const p of points) path.lineTo(...p);
      path.closePath();
      paths.push({face,path});
      const partition = tiled && !model.overview ? FaceInspector.tiling(model,face) : null;
      const color = tiled ? FaceInspector.tileColor(partition ? partition.pieces[0].length : face.sides)
        : face.color || colors[face.kind][1];
      const x = points.reduce((s,p)=>s+p[0],0)/points.length;
      const y = points.reduce((s,p)=>s+p[1],0)/points.length;
      const gradient = ctx.createLinearGradient(x-scale*.36,y-scale*.45,x+scale*.36,y+scale*.45);
      gradient.addColorStop(0,shade(color,tone+.095));
      gradient.addColorStop(1,shade(color,tone-.095));
      ctx.fillStyle = gradient;
      ctx.fill(path);
      if (partition?.pieces.length>1) drawTiles(partition,project,tone);
      if (!model.overview && (!model.dense || face.v.length>4)) ctx.stroke(path);
      if (contacts) {
        for (const i of face.v) front.add(i);
        if (labels && face.node != null && depth > .18) captions.push([contacts.node(face.node),x,y]);
        if (labels && face.bevel != null && depth > .18) captions.push([contacts.edge(face.bevel),x,y]);
      }
      if (labels && face.panel != null && points.length>=5 && depth > .12) {
        captions.push([name(face.panel),x,y]);
      }
    }
    if (contacts) {
      // Use exactly the same visible segments for drawing and picking. Both
      // endpoints can be on the silhouette even when the edge is behind it.
      for (const {site,v:[a,b]} of model.opened) {
        if (paths.some(({face})=>face.v.includes(a) && face.v.includes(b))) {
          openings.push({site,a:projected[a],b:projected[b]});
        }
      }
      mark(ctx,model,front,projected,labels,captions,w,openings,active);
      if(contacts.frames)contacts.frames(ctx,project,eye,true);
    }
    ctx.textBaseline='middle';
    ctx.textAlign='center';
    ctx.font='650 15px "DM Sans",sans-serif';
    for (const [text,x,y] of captions) {
      ctx.fillStyle = '#ffffffed';
      ctx.beginPath();
      if (text.length>2) {
        const width=ctx.measureText(text).width+14;
        ctx.roundRect(x-width/2,y-12,width,24,12);
      } else ctx.arc(x,y,contacts?14:13,0,Math.PI*2);
      ctx.fill();
      ctx.fillStyle = '#14324a';
      ctx.fillText(text,x,y+1);
    }
  }

  function findFace(e) {
    return paths.find(({path})=>ctx.isPointInPath(path,e.offsetX*canvas.width/canvas.clientWidth,
      e.offsetY*canvas.height/canvas.clientHeight))?.face;
  }
  function findOpening(e) {
    // Pointer offsets and projected points are both in CSS pixels.
    let nearest = null, limit = e.pointerType==='touch' ? 13 : 7;
    for (const {site,a,b} of openings) {
      const dx=b[0]-a[0], dy=b[1]-a[1], x=e.offsetX-a[0], y=e.offsetY-a[1];
      const t=Math.max(0,Math.min(1,(x*dx+y*dy)/(dx*dx+dy*dy || 1)));
      const d=Math.hypot(x-t*dx,y-t*dy);
      if (d<limit) {
        nearest=site;
        limit=d;
      }
    }
    return nearest;
  }
  const tip = get('tip');
  const pointers = new Map();
  let moved, start, startSite, startRecipe, startInspect, inspecting=false;
  const distance = () => Math.hypot(...diff(...pointers.values()));
  const dragged = e => Math.hypot(e.clientX-start[0],e.clientY-start[1]) > (startSite!=null && e.pointerType==='touch' ? 7 : 3);
  function clearHover() {
    tip.hidden = true;
    if (highlighted!=null) draw();
  }
  function inspectMode(active){
    inspecting=active;
    get('inspect').setAttribute('aria-pressed',active);
    get('inspectHint').hidden=!active;
    canvas.classList.toggle('inspecting',active);
    clearHover();
  }
  function inspect(face){
    if(!face || isMap || get('dialog').open) return;
    inspectMode(false);
    if (contacts?.inspect?.(face)) return;
    FaceInspector.open(model,face,origin,(f,horizontal)=>{
      // Preserve the orientation of the numbered drawing when returning to 3D.
      eye=unit(f.normal);
      right=unit(horizontal);
      up=cross(eye,right);
      draw();
    });
  }
  get('inspect').onclick=()=>inspectMode(!inspecting);
  get('viewport').setAttribute('aria-keyshortcuts','I');
  // macOS can deliver Control-click as a secondary click. Intercept the
  // context menu on faces and consume any pending primary pointer-up.
  canvas.oncontextmenu=e=>{
    const f=findFace(e);
    if(!f)return;
    e.preventDefault();
    moved=true;
    inspect(f);
  };
  canvas.onpointerdown = e => {
    if (e.button !== 0) return;
    canvas.setPointerCapture(e.pointerId);
    start = [e.clientX,e.clientY];
    startInspect=inspecting||e.ctrlKey;
    startSite = startInspect?null:findOpening(e);
    startRecipe = recipe;
    pointers.set(e.pointerId,start);
    moved = pointers.size > 1;
    clearHover();
  };
  canvas.onpointermove = e => {
    if (!pointers.has(e.pointerId)) {
      if (e.pointerType !== 'mouse') return;
      const site = inspecting||e.ctrlKey?null:findOpening(e);
      if (site!==highlighted) draw(site);
      const f = site==null && findFace(e);
      tip.hidden = site==null && !f;
      if (!tip.hidden) {
        if(site==null){
          tip.textContent=model.overview?origin(f):FaceInspector.measure(model,f).title+' · '+origin(f);
          if (tiled && !model.overview) {
            const pieces=document.createElement('div');
            pieces.textContent=tileInventory([f]).map(x=>x.label).join(' + ');
            tip.append(pieces);
          }
          const hint=document.createElement('small');
          hint.textContent=inspecting||e.ctrlKey?'Click to inspect':'Ctrl-click to inspect';
          tip.append(hint);
        }else tip.textContent='Close '+contacts.edge(site);
        tip.style.left = Math.max(0, Math.min(e.offsetX+14,canvas.clientWidth-tip.offsetWidth-6))+'px';
        tip.style.top = (e.offsetY<tip.offsetHeight+10?e.offsetY+14:e.offsetY-tip.offsetHeight-10)+'px';
      }
      return;
    }
    const p = [e.clientX,e.clientY];
    const [dx,dy] = diff(p,pointers.get(e.pointerId));
    const before = pointers.size===2 ? distance() : 0;
    pointers.set(e.pointerId,p);
    if (before > 0) magnify(distance()/before);
    else if (pointers.size === 1) {
      if (dragged(e)) moved = true;
      if (moved) turn(dx*.009,dy*.009);
    }
  };
  canvas.onpointerup = e => {
    if (!pointers.delete(e.pointerId) || moved || dragged(e) || startRecipe!==recipe || isMap) return;
    if(startInspect||e.ctrlKey){inspect(findFace(e));return;}
    if (startSite!=null) {
      if (findOpening(e)===startSite) recipe.closeOpening(startSite);
      return;
    }
    const face = findFace(e);
    if (face) aim(face.normal);
  };
  canvas.onpointerleave = clearHover;
  canvas.onpointercancel = canvas.onlostpointercapture = e => pointers.delete(e.pointerId);
  canvas.onwheel = e => {
    e.preventDefault();
    tip.hidden = true;
    magnify(Math.exp(-.0015*e.deltaY*(e.deltaMode===1?20:1)));
  };
  get('viewport').onkeydown = e => {
    const dirs = {ArrowLeft:[-.17,0],ArrowRight:[.17,0],ArrowUp:[0,-.17],ArrowDown:[0,.17]};
    if (e.key.toLowerCase()==='i' && !e.metaKey && !e.ctrlKey && !e.altKey && model) {
      inspect(model.faces.reduce((a,b)=>dot(a.normal,eye)>dot(b.normal,eye)?a:b));
    } else if (e.key==='Escape'&&inspecting) {inspectMode(false);e.stopPropagation();}
    else if (dirs[e.key]) turn(...dirs[e.key]);
    else if (['+','=','-'].includes(e.key)) magnify(e.key==='-' ? .85 : 1/.85);
    else if (e.key==='Home') reset();
    else return;
    e.preventDefault();
  };
  get('plus').onclick = () => magnify(1.18);
  get('minus').onclick = () => magnify(1/1.18);
  get('turn').onclick = () => turn(Math.PI/6,0);
  get('home').onclick = reset;
  get('labels').onclick = () => {
    labels = !labels;
    get('labels').setAttribute('aria-pressed',labels);
    draw();
  };

  // Schlegel diagram of the dual icosahedron. ABC bounds the outer triangle.
  const layout = [[0,-257],[-300,233],[300,233],[105,1],[0,-72],[-105,1],
                  [0,184],[124,140],[46,41],[-46,41],[-124,140],[0,112]];
  function panelLock(i) {
    if (recipe.bare) return 'Original dodecahedron';
    if (recipe.M.includes(i) || recipe.U.includes(i)) return '';
    const neighbors = host.edges.filter(e=>e.includes(i)).flat();
    if (recipe.U.some(u=>neighbors.includes(u))) return 'Adjacent to a cupola seat';
    if (recipe.M.some(m=>neighbors.includes(m))) return 'Required by a modified center';
    return '';
  }

  function drawMap() {
    if (contacts) return contacts.draw(recipe,onEdge);
    const graph = get('graph');
    const previous = document.activeElement?.dataset.key;
    const hint = get('mapHint');
    const basic = recipe.bare ? 'Each point represents an original face.' : 'Select an edge to toggle a bevel or a panel to change its state.';
    hint.textContent = basic;
    graph.replaceChildren();
    function item(key,desc,html,action) {
      const g = document.createElementNS('http://www.w3.org/2000/svg','g');
      g.innerHTML = html;
      g.dataset.key = key;
      g.setAttribute('aria-label',desc);
      g.onmouseenter = g.onfocus = () => {hint.textContent = desc;};
      g.onmouseleave = g.onblur = () => {hint.textContent = basic;};
      if (action) {
        g.setAttribute('tabindex',0);
        g.setAttribute('role','button');
        g.onclick = action;
        g.onkeydown = e => {
          if (e.key==='Enter' || e.key===' ') {
            e.preventDefault();
            action();
          }
        };
      }
      graph.append(g);
    }
    host.edges.forEach(([a,b],i)=>{
      const free = recipe.free.includes(i);
      const required = recipe.forced.includes(i);
      const on = recipe.S.includes(i);
      const color = required ? 'var(--required-edge,#185c78)' : on ? '#ed8e27' : free || recipe.bare ? '#869fb0' : '#9e96bb';
      const text = free ? (on ? 'Remove bevel' : 'Add bevel') :
        recipe.bare ? 'Original edge' : required ? 'Bevel required by a collapsed panel' : 'Blocked by a cupola seat';
      const coords = 'x1="'+layout[a][0]+'" y1="'+layout[a][1]+'" x2="'+layout[b][0]+'" y2="'+layout[b][1]+'"';
      const line = '<line '+coords+' stroke="'+color+'" stroke-width="'+(on?6:3)+'" '+
        (free || on || recipe.bare ? '' : 'stroke-dasharray="8 6"')+'/>';
      item('e'+i,edgeName(i)+' · '+text,line+'<line '+coords+' stroke="transparent" stroke-width="26"/>',
        free ? ()=>onEdge(i) : null);
    });
    layout.forEach(([x,y],i)=>{
      const kind = recipe.M.includes(i) ? 'center' : recipe.U.includes(i) ? 'seat' :
        recipe.D.includes(i) ? 'collapse' : 'panel';
      const reason = panelLock(i);
      let label = reason || (kind==='collapse' ? 'Restore decagonal panel' : 'Collapse to a pentagon');
      const phase = recipe.phases[recipe.M.indexOf(i)];
      if (kind==='seat') label = recipe.T.includes(i) ? 'Restore whole cupola' : 'Cut cupola';
      if (kind==='center') label = ['Replace decagon with gyrated cupola','Cut gyrated cupola','Replace cut cupola with decagon'][phase];
      const cut = recipe.T.includes(i) || phase===2;
      const mark = cut || phase===0 ? '<circle cx="'+x+'" cy="'+y+'" r="17" stroke="#364259" fill="none" stroke-width="2"'+
        (phase===0 ? ' stroke-dasharray="3 4"' : '')+'/>' : '';
      const circle = '<circle cx="'+x+'" cy="'+y+'" r="22" fill="'+colors[kind][1]+'" stroke="#25485f" stroke-width="2"/>';
      item('p'+i,name(i)+' · '+label,circle+mark+'<text x="'+x+'" y="'+y+'">'+name(i)+'</text>',
        reason ? null : ()=>onPanel(i));
    });
    if (previous) graph.querySelector('[data-key="'+previous+'"]')?.focus({preventScroll:true});
  }
  function switchTo(map,tiles=false) {
    inspectMode(false);
    isMap = map;
    tiled = tiles && !map;
    get('workspace').classList.toggle('map-mode',map);
    get('mapbox').hidden = !map;
    get('viewport').hidden = map;
    get('labels').hidden = map;
    document.querySelector('.toolstack').hidden = map;
    get('gesture').hidden = map;
    get('model').setAttribute('aria-pressed',!map&&!tiled);
    get('tiles').setAttribute('aria-pressed',tiled);
    get('map').setAttribute('aria-pressed',map);
    tip.hidden = true;
    drawLegend();
    if (map) drawMap();
    else draw();
  }
  get('model').onclick = ()=>switchTo(false);
  get('tiles').onclick = ()=>switchTo(false,true);
  get('map').onclick = ()=>switchTo(true);
  function show(data,solid,editEdge,editPanel) {
    inspectMode(false);
    if(get('dialog').open&&get('dialog').dataset.mode==='face')get('dialog').close();
    recipe = data;
    contacts = data.contactMap;
    model = solid;
    tip.hidden = true;
    onEdge = editEdge;
    onPanel = editPanel;
    radius = Math.max(model.frameRadius||0,...model.vertices.map(p=>Math.hypot(...p)));
    for (const f of model.faces) {
      const [a,b,c] = f.v.map(i=>model.vertices[i]);
      f.normal = unit(cross(diff(b,a),diff(c,a)));
    }
    drawLegend();
    if (isMap) drawMap();
    else draw();
  }
  new ResizeObserver(()=>draw()).observe(get('viewport'));
  reset();
  return {show, switchTo, reset, name, edgeName, drawMap, focusBevel, focusOpening, inspect};
})();
