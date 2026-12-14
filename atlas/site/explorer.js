(() => {
  'use strict';
  const {$, icon, num, sum, plur, setNumber, field, chooser, modal} = AtlasUI;
  const ordered = list => list.slice().sort((a,b)=>a-b);
  const letters = ids => ids.map(View.name).join(', ') || 'None';
  const edgeNames = edges => edges.map(View.edgeName).join(' ');
  const phases = ['Flat', 'Whole', 'Cut'];
  const id = host.symmetries.findIndex(p=>p.every((x,i)=>x===i));
  const edgePerms = host.symmetries.map(p=>host.edges.map(([a,b])=>
    host.edges.findIndex(e=>e.includes(p[a]) && e.includes(p[b]))));
  const mapped = (indices,p) => ordered(indices.map(i=>p[i]));
  const same = (a,b) => a.length===b.length && a.every((x,i)=>x===b[i]);
  const keys = ['U','T','M','phases','depth','D'];
  const totals = {};
  function compare(a,b) {
    for (const key of keys) {
      if (key==='depth') {
        if (a.D.length!==b.D.length) return a.D.length-b.D.length;
        continue;
      }
      const left = a[key], right = b[key];
      if (left.length!==right.length) return left.length-right.length;
      for (let i=0;i<left.length;i++) if (left[i]!==right[i]) return left[i]-right[i];
    }
    return 0;
  }
  for (const [key,groups] of Object.entries(atlas)) {
    let start = 1;
    groups.sort(compare);
    for (const g of groups) {
      g.start = start;
      start += sum(g.counts);
    }
    totals[key] = start-1;
  }
  const bare = {U:[],M:[],phases:[],T:[],D:[],S:[],free:[],forced:[],bare:true};
  totals.bare = 1;
  const rank = (g,k,i) => g.start + sum(g.counts.slice(0,k)) + i;
  const state = {key:'',n:0,g:null,k:0,i:0,orientation:id};
  let recipe, mesh;
  function transform(group,orientation,S) {
    const p = host.symmetries[orientation], e = edgePerms[orientation];
    const panels = list => mapped(list,p);
    const M = panels(group.M);
    return {U:panels(group.U),T:panels(group.T),D:panels(group.D),M,
      phases:M.map(m=>group.phases[group.M.indexOf(p.indexOf(m))]),
      S:mapped(S,e),forced:mapped(group.forced,e),free:mapped(group.free,e)};
  }
  const F=typeof FaceFilter==='undefined'?null:FaceFilter;
  const base=key=>F.cell(key)[1]-1;
  const cellRange=key=>F.range(1,totals[key],base(key));
  const groupRange=(key,g)=>F.range(g.start,sum(g.counts),base(key));
  for (let m=0;m<4;m++) {
    const row = $('matrix').insertRow();
    row.innerHTML = '<th scope="row">'+m+'</th>';
    for (let u=0;u<4;u++) {
      const key = m+','+u;
      const cell = row.insertCell();
      const count = totals[key] && cellRange(key).size;
      if (!count) {
        cell.textContent = '0';
        continue;
      }
      const btn = document.createElement('button');
      btn.dataset.family = key;
      btn.textContent = num(count);
      btn.setAttribute('aria-label',plur(m,'modified center')+', '+plur(u,'seat')+', '+num(count)+' types');
      btn.onclick = () => openFamily(key);
      cell.append(btn);
    }
  }
  function openFamily(key) {
    if (key !== state.key) select(key,cellRange(key).first);
    if (matchMedia('(max-width:900px)').matches) $('workspace').scrollIntoView({block:'nearest'});
  }
  if (!cellRange('bare').size) {
    $('bare').disabled = true;
    $('bare').querySelector('span').textContent = '0';
  }
  $('bare').onclick = () => openFamily('bare');

  function select(key, n, orientation = id, writeHash = true) {
    if (!F.allow(F.absolute(key,n))) return;
    const isBare = key === 'bare';
    const old = state.key;
    if (isBare) {
      recipe = bare;
      Object.assign(state,{key,n:1,g:null,k:0,i:0,orientation:id});
    } else {
      const g = atlas[key].findLast(group=>group.start <= n);
      let i = n-g.start, k = 0;
      while (i >= g.counts[k]) i -= g.counts[k++];
      Object.assign(state,{key,n,g,k,i,orientation});
      recipe = transform(g,orientation,bevels(g,k,i));
    }
    if (writeHash) {
      const hash = isBare ? 'bare' : key.replace(',','-')+'-'+n+(orientation===id?'':'-'+orientation);
      if (location.hash !== '#'+hash) history.replaceState(null,'','#'+hash);
    }
    for (const btn of document.querySelectorAll('[data-family]')) {
      btn.setAttribute('aria-pressed',btn.dataset.family===key);
    }
    $('bare').setAttribute('aria-pressed',isBare);
    const [m,u] = key.split(',').map(Number);
    document.querySelectorAll('thead th').forEach((th,i)=>th.classList.toggle('active',i===u+1));
    document.querySelectorAll('#matrix th').forEach((th,i)=>th.classList.toggle('active',i===m));
    mesh = buildSolid(recipe);
    const v = mesh.vertices.length, f = mesh.faces.length;
    $('stats').innerHTML = [[v,'vertices'],[v+f-2,'edges'],[f,'faces']].map(([n,label])=>'<span><strong>'+n+'</strong> '+label+'</span>').join('');
    $('solid').setAttribute('aria-label',isBare?'Bare dodecahedron':plur(m,'modified center')+', '+plur(u,'seat')+', type '+num(n));
    renderChoices();
    renderPager();
    F.pager();
    if (key!==old) View.reset();
    View.show(recipe,mesh,editEdge,editPanel);
  }

  // Map edits keep the current lettering. Find a canonical placement first,
  // then the bevel orbit, and retain the symmetry to the displayed diagram.
  function resolve({D,S,T=recipe.T,centerStates=recipe.phases}) {
    const groupChoices = atlas[state.key].filter(g=>g.D.length===D.length &&
      same(g.U,state.g.U) && same(g.M,state.g.M) && g.T.length===T.length &&
      same(g.phases,ordered(centerStates)));
    for (const g of groupChoices) {
      let canonical = null, index;
      const k = S.length-g.forced.length;
      if (k<0 || k>g.free.length) continue;
      for (let a=0;a<host.symmetries.length;a++) {
        const p = host.symmetries[a];
        if (!same(mapped(g.D,p),D) || !same(mapped(g.U,p),recipe.U) ||
            !same(mapped(g.T,p),T) || !same(mapped(g.M,p),recipe.M)) continue;
        if (g.M.some((m,j)=>centerStates[recipe.M.indexOf(p[m])]!==g.phases[j])) continue;
        if (!canonical) {
          const back = S.map(e=>edgePerms[a].indexOf(e));
          index = locate(g,back);
          canonical = bevels(g,k,index);
        }
        if (same(mapped(canonical,edgePerms[a]),S)) {
          select(state.key,rank(g,k,index),a);
          return;
        }
      }
    }
    throw Error('Cannot identify this panel placement');
  }
  const toggle = (set,i) => set.includes(i) ? set.filter(j=>j!==i) : ordered([...set,i]);
  function editEdge(i) {
    resolve({D:recipe.D,S:toggle(recipe.S,i)});
  }
  function editPanel(i) {
    if (recipe.U.includes(i)) {
      resolve({D:recipe.D, S:recipe.S, T:toggle(recipe.T,i)});
      return;
    }
    if (recipe.M.includes(i)) {
      const centerStates = recipe.phases.slice();
      const j = recipe.M.indexOf(i);
      centerStates[j] = (centerStates[j]+1)%3;
      resolve({D:recipe.D,S:recipe.S,centerStates});
      return;
    }
    const D = toggle(recipe.D,i);
    const S = new Set(recipe.S);
    host.edges.forEach(([a,b],e)=>{if (D.includes(a)||D.includes(b)) S.add(e);});
    resolve({D,S:ordered([...S])});
  }

  function renderPager() {
    const total = totals[state.key];
    const n = state.n;
    $('prev').disabled = n===1;
    $('next').disabled = n===total;
    $('random').hidden = total<2;
    if (recipe.bare) {
      $('type-input').textContent = 'Bare dodecahedron';
      return;
    }
    $('type-input').innerHTML = '<label class="count-input">Type <input aria-label="Type number in this cell"> of '+num(total)+'</label>';
    setNumber($('type-input').querySelector('input'),n,total,i=>select(state.key,i));
  }
  $('prev').onclick = ()=>select(state.key,state.n-1);
  $('next').onclick = ()=>select(state.key,state.n+1);
  $('random').onclick = ()=>{
    const other = 1+Math.floor(Math.random()*(totals[state.key]-1));
    select(state.key,other>=state.n ? other+1 : other);
  };

  function renderChoices() {
    $('selectors').replaceChildren();
    $('selection').replaceChildren();
    if (recipe.bare) {
      $('selection').textContent = 'The original dodecahedron has twelve pentagonal faces. Select a table entry to explore decorations of its truncated form.';
      return;
    }
    const {key,g,k,i,orientation} = state;
    const display = host.symmetries[orientation];
    let pool = F.active ? atlas[key].filter(g=>groupRange(key,g).size) : atlas[key];
    function pick(parent, label, property, format, compact) {
      const token = group => property==='depth' ? String(group.D.length) : group[property].join(',');
      const options = new Map();
      for (const group of pool) {
        const value = token(group);
        if (!options.has(value)) options.set(value,{value,title:format(group)});
      }
      const eligible = pool;
      chooser(parent,label,[...options.values()],token(g),value=>{
        let candidates = eligible.filter(group=>token(group)===value);
        // Keep subsequent choices whenever they are still available.
        for (const other of keys.slice(keys.indexOf(property)+1)) {
          const matches = candidates.filter(x=> other==='depth' ? x.D.length===g.D.length : same(x[other],g[other]));
          if (matches.length) candidates = matches;
        }
        const next = candidates[0];
        if (F.active) {
          select(key,groupRange(key,next).first,orientation);
        } else if (property==='T') {
          resolve({D:recipe.D,S:recipe.S,T:mapped(next.T,display)});
        } else if (property==='phases') {
          resolve({D:recipe.D,S:recipe.S,centerStates:transform(next,orientation,[]).phases});
        } else {
          const weight = Math.min(k,next.free.length);
          const index = Math.min(i,next.counts[weight]-1);
          select(key,rank(next,weight,index),orientation);
        }
      },compact);
      pool = eligible.filter(group=>token(group)===token(g));
    }
    const shown = ids=>letters(mapped(ids,display));
    const placement = ids => {
      const suffix = ids.length===2 ? (host.normals[ids[0]].every((x,j)=>Math.abs(x+host.normals[ids[1]][j])<1e-7) ? ' · opposite' : ' · distance 2') : '';
      return shown(ids)+suffix;
    };
    pick(field('U','Cupola seats'),'Cupola seats','U',x=>placement(x.U));
    if (g.U.length) pick(field('T','Cut cupolas'),'Cut cupolas','T',x=>x.T.length ? shown(x.T) : 'None · all whole');
    if (g.M.length) {
      pick(field('M','Modified centers'),'Modified centers','M',x=>placement(x.M));
      pick(field('','Center states'),'Center states','phases',x=>transform(x,orientation,[]).phases.map(p=>phases[p]).join(' · '));
    }
    const panels = field('D','Collapsed panels');
    const depths = new Set(pool.map(x=>x.D.length));
    if (depths.size>1) pick(panels,'Number of collapsed panels','depth',x=>x.D.length,true);
    pick(panels,'Collapsed panel pattern','D',x=>x.D.length===12 ? 'All panels' : shown(x.D).replaceAll(', ',''));
    const span=w=>F.range(rank(g,w,0),g.counts[w],base(key));
    const counts = g.counts.map((n,w)=>({value:w,title: (g.forced.length+w)+' total · '+w+' optional'})).filter(o=>span(o.value).size);
    chooser(field('S','Beveled edges'),'Number of beveled edges',counts,k,
      w=>select(key,span(+w).first,orientation));
    const total = span(k).size, pos=span(k).index(state.n);
    const step = field('','Edge pattern');
    step.innerHTML = '<div class="step"><button aria-label="Previous edge pattern">'+icon('left')+
      '</button><input aria-label="Edge pattern number"><span>of '+num(total)+'</span><button aria-label="Next edge pattern">'+icon('right')+'</button></div>';
    const [prev,next] = step.querySelectorAll('button');
    function showPattern(position) { select(key,span(k).at(position-1),orientation); }
    prev.disabled = pos===0;
    next.disabled = pos===total-1;
    prev.onclick = ()=>showPattern(pos);
    next.onclick = ()=>showPattern(pos+2);
    setNumber(step.querySelector('input'),pos+1,total,showPattern);
    $('selection').innerHTML = '<div class="edge-summary"><span>'+g.forced.length+' required · '+g.free.length+
      ' free edges</span><button id="edit">'+icon('map')+'Edit on map</button></div><div class="edge-list">'+
      (edgeNames(recipe.S)||'No bevels selected')+'</div>';
    $('edit').onclick = () => { View.switchTo(true); $('workspace').scrollIntoView({block:'nearest'}); };
  }

  $('details').onclick = () => {
    const title = recipe.bare ? 'Bare dodecahedron' : 'Type '+num(state.n)+' of '+num(totals[state.key]);
    const fields = {U:letters(recipe.U),T:letters(recipe.T),M:recipe.M.map((m,j)=>View.name(m)+' · '+phases[recipe.phases[j]]).join(', ')||'None',
      D:letters(recipe.D),S:edgeNames(recipe.S)||'None'};
    const sets = Object.entries(fields).map(([label,value])=>'<dt>'+label+'</dt><dd>'+value+'</dd>').join('');
    function table(name,header,rows) {
      return '<details><summary>'+name+' ('+rows.length+')</summary><table><thead><tr>'+
        header.map(x=>'<th>'+x+'</th>').join('')+'</tr></thead><tbody>'+
        rows.map((row,j)=>'<tr><td>'+j+'</td>'+row.map(v=>'<td>'+v+'</td>').join('')+'</tr>').join('')+
        '</tbody></table></details>';
    }
    modal(title,(recipe.bare?'':'<p>Panel letters name the original faces. Each pair in <em>S</em> names their shared edge.</p><dl>'+sets+'</dl>')+
      '<h3>Displayed realization</h3><p>Coordinates use the original dodecahedron’s inradius as one unit. Facet cycles list the vertex indices in outward order.</p>'+
      table('Vertex coordinates',['ID','x','y','z'],mesh.vertices.map(p=>p.map(x=>Number(x.toFixed(6)))))+
      table('Facet cycles',['ID','Vertices'],mesh.faces.map(f=>[f.v.join(' ')]))+
      '<button id="download" class="bordered">'+icon('download')+'Download JSON</button>');
    $('download').onclick = () => {
      const link = document.createElement('a');
      const data = {cell:state.key,number:state.n,sets:fields,edgeLabels:host.edges.map((_,i)=>View.edgeName(i)),
        panelLabels:host.normals.map((_,i)=>View.name(i)),recipe,vertices:mesh.vertices,faces:mesh.faces};
      link.href = URL.createObjectURL(new Blob([JSON.stringify(data,null,2)],{type:'application/json'}));
      link.download = 'dodecahedron-'+location.hash.slice(1)+'.json';
      link.click();
      setTimeout(()=>URL.revokeObjectURL(link.href),1500);
    };
  };
  AtlasUI.bindNavigation(()=>select('0,0',1), hash=>{
    if (hash==='#bare') {
      select('bare',1);
      return true;
    }
    const [m,u,n,a=id] = hash.slice(1).split('-').map(Number);
    const key = m+','+u;
    if (atlas[key] && Number.isInteger(n) && n>0 && n<=totals[key] && host.symmetries[a]) {
      select(key,n,a);
      return true;
    }
    return false;
  });
})();
