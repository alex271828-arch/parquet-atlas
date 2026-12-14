(() => {
  'use strict';
  const {$,modal,num}=AtlasUI;
  const F=FaceFilter, {kinds,hash}=InfiniteFamilies, {colors,preview}=InfiniteUI;
  const matches=F.infinite?.map(({kind,n})=>({kind,n:BigInt(n)}));
  const start=matches?.[0]||{kind:'prism',n:3n};
  const available=id=>matches?.filter(m=>m.kind===id);
  const order=(id,n)=>matches?.findIndex(m=>m.kind===id&&m.n===n);
  const valid=(id,n)=>n>=3n&&(!matches||order(id,n)>=0);
  const name=id=>kinds.find(k=>k.id===id).name;
  const compact=k=>String(k).length>14?String(k).slice(0,6)+'… ('+String(k).length+' digits)':num(k);
  const polygon=k=>({3:'triangle',4:'square',5:'pentagon',6:'hexagon',7:'heptagon',8:'octagon',9:'nonagon',10:'decagon',12:'dodecagon'})[k]||compact(k)+'-gon';
  const zone={base:'Base',section:'Cut face',triangle:'Triangle',square:'Square',trapezoid:'Trapezoid Z'};
  const heights={prism:['0','1'],antiprism:['0','1'],end:['0','1/2'],middle:['1/3','2/3']};
  let state;
  function inventory(kind,n){
    const prism=kind==='prism',end=kind==='end',middle=kind==='middle';
    const rows=[];
    if(!middle)rows.push({role:'base',count:end?1n:2n,sides:n,text:'Regular '+polygon(n),lengths:'1'});
    if(end||middle)rows.push({role:'section',count:end?1n:2n,sides:n*2n,
      text:(end?'Regular ':'Equiangular ')+polygon(n*2n),lengths:end?'½':'⅓, ⅔ alternating'});
    if(prism)rows.push({role:'square',count:n,sides:4n,text:'Square',lengths:'1'});
    else if(!middle)rows.push({role:'triangle',count:end?n:n*2n,sides:3n,text:'Equilateral triangle',lengths:end?'½':'1'});
    if(end||middle)rows.push({role:'trapezoid',count:end?n:n*2n,sides:4n,text:'Trapezoid Z · 3366',lengths:end?'1, ½, ½, ½':'⅔, ⅓, ⅓, ⅓'});
    return rows;
  }
  function counts(kind,n){
    const V=(kind==='middle'?4n:kind==='end'?3n:2n)*n;
    const F=(kind==='prism'?n:n*2n)+2n;
    return {V,E:V+F-2n,F};
  }
  // The fraction along each side edge equals the fraction of the parent's
  // height. Unfolding preserves the true lengths of the panels.
  function belt(kind,n){
    const prism=kind==='prism',end=kind==='end',middle=kind==='middle';
    const lo=middle?1/3:0,hi=end?0.5:middle?2/3:1;
    const w=128,h=w*(prism?1:Math.sqrt(3)/2),Y=t=>204-t*h;
    const X=(i,t,sign=1)=>42+w*(i+(prism?0:sign*.5*t));
    const a=(i,t)=>[X(i,t),Y(t)],b=(i,t)=>[X(i,t,-1),Y(t)];
    const outline=(points,role,opacity)=>'<polygon points="'+points.join(' ')+'" fill="'+(colors[role]||'none')+
      '" stroke="'+(role?'#284761':'currentColor')+'" stroke-width="1.5" stroke-linejoin="round" opacity="'+opacity+'"/>';
    let svg='<svg role="img" aria-label="Three repeats of the unfolded lateral belt" viewBox="0 0 546 278">'+
      '<text x="266" y="32" font-size="19" font-weight="600" text-anchor="middle">One repeat of the belt</text>';
    const faces=(i,l,u,draw,opacity)=>{
      let out=outline([a(i,l),b(i+1,l),b(i+1,u),a(i,u)],draw?(prism?'square':hi===1?'triangle':'trapezoid'):null,opacity);
      if(!prism)out+=outline([b(i+1,l),a(i+1,l),a(i+1,u),b(i+1,u)],draw?(middle?'trapezoid':'triangle'):null,opacity);
      return out;
    };
    if(end||middle)for(let i=0;i<3;i++)svg+=faces(i,0,1,false,.3);
    for(const i of [0,2,1])svg+=faces(i,lo,hi,true,i===1?1:.37);
    for(const [t,label] of [[lo,heights[kind][0]],[hi,heights[kind][1]]]){
      svg+='<path d="M19 '+Y(t)+'H490" stroke="currentColor" stroke-width="1.3" stroke-dasharray="5 5"/>'+
        '<text x="498" y="'+(Y(t)+6)+'" font-size="18">'+label+'</text>';
    }
    const x=X(1,lo);
    svg+='<path d="M'+x+' 220v9h128v-9" fill="none" stroke="currentColor" stroke-width="1.5"/>'+
      '<text x="'+(x+64)+'" y="257" font-size="17" text-anchor="middle">Repeat × '+compact(n)+'</text></svg>';
    $('belt').innerHTML=svg;
    $('mapHint').textContent='The scale at right gives the fraction of the parent’s height. '+
      (end||middle?'Faint outlines show the part cut away.':'The side faces are shown at their true proportions.');
  }

  function render(kind,n){
    const mesh=n>4096n?InfiniteGeometry.overview(kind,n):InfiniteGeometry.build(kind,Number(n));
    const rows=inventory(kind,n),vef=counts(kind,n),positions={};
    state={kind,n,mesh,rows,vef};
    mesh.dense=n>384n;
    for(const [i,face] of mesh.faces.entries()){
      const role=face.role;
      positions[role]=(positions[role]||0)+1;
      face.color=colors[role];
      face.label=i<2?(i?'Upper ':'Lower ')+zone[role].toLowerCase():zone[role]+' '+positions[role];
      if(i<2||n<=12n)face.node=i;
    }
    const info=f=>rows.find(r=>r.role===f.role);
    const contactMap={
      tileNames:{4:'square'},
      describe:f=>(mesh.overview?info(f).text+' · ':'')+f.label,
      node:i=>i<2?zone[mesh.faces[i].role]:String(i),
      legend:(_,map,palette,swatch)=>rows.filter(r=>!map||!['base','section'].includes(r.role))
        .map(r=>swatch(zone[r.role]+' × '+compact(r.count),colors[r.role])).join(''),
      tileLegend(swatch){
        const triangles=rows.reduce((s,r)=>s+(r.role==='trapezoid'?3n:r.role==='triangle'?1n:0n)*r.count,0n);
        return rows.filter(r=>!['triangle','trapezoid'].includes(r.role)).map(r=>
          swatch(compact(r.count)+' × '+polygon(r.sides),FaceInspector.tileColor(r.sides))).join('')+
          (triangles?swatch(compact(triangles)+' triangles',FaceInspector.tileColor(3)):'');
      },
      draw:()=>belt(kind,n),
      frames(ctx,project,eye,front){
        if(mesh.overview&&!front)InfiniteGeometry.silhouette(ctx,project,mesh);
      },
      inspect(f){
        if(!mesh.overview&&f.v.length<=64)return false;
        const r=info(f);
        modal(r.text,'<p>'+f.label+' · one equiangular tile</p><dl><dt>k</dt><dd>'+r.sides+
          ' sides</dd><dt>∠</dt><dd>180° − 360° / '+r.sides+'</dd><dt>ℓ</dt><dd>'+r.lengths+
          ' in parent edge units</dd></dl>'+(mesh.overview?'<p>The viewer samples this rim. The side count and lengths are exact.</p>':''));
        $('dialog').dataset.mode='face';
        return true;
      }
    };
    $('overview').hidden=!mesh.overview;
    $('solid').setAttribute('aria-label','Rotatable '+name(kind).toLowerCase()+', n = '+n);
    View.show({kind,contactMap},mesh);
    const i=order(kind,n);
    $('n').value=String(n);
    $('n').removeAttribute('aria-invalid');
    $('inf-error').hidden=true;
    const allowed=available(kind);
    const pos=allowed?.findIndex(m=>m.n===n);
    $('down').disabled=matches?pos===0:n===3n;
    $('up').disabled=matches?pos===allowed.length-1:false;
    $('prev').disabled=matches?i===0:n===3n;
    $('next').disabled=matches?i===matches.length-1:false;
    $('type-input').innerHTML='<span>'+name(kind)+' · <i>n</i> = '+compact(n)+'</span>'+
      (matches?'<small>Match '+(i+1)+' of '+matches.length+'</small>':'');
    $('type-input').title=name(kind)+' · n = '+n;
    $('stats').innerHTML=Object.entries(vef).map(([letter,k])=>'<span title="'+letter+' = '+k+'">'+
      letter+' <strong>'+num(k)+'</strong></span>').join('');
    for(const btn of $('inf-kinds').children)btn.setAttribute('aria-pressed',btn.dataset.kind===kind);
    $('allowed-n').hidden=!matches;
    if(matches){
      $('allowed-n').innerHTML=allowed.map(m=>'<button data-n="'+m.n+'" aria-pressed="'+(m.n===n)+'">'+m.n+'</button>').join('');
    }
    const cut=kind==='middle'||kind==='end';
    $('parameter').textContent=cut?'Parent base':'Base sides';
    $('n-note').textContent=matches?'Matching values of n with the current face filter':
      cut?'Count the sides of the original antiprism’s base (n ≥ 3).':'Enter any integer from 3 upwards.';
    const original=String(n).length>14?'n':compact(n);
    $('inf-how').textContent=({
      prism:'Join two regular bases with '+compact(n)+' squares.'+(n===4n?' This gives the cube.':''),
      antiprism:'Turn the upper base by half a step (180°/'+original+'). Join the bases with '+compact(2n*n)+' equilateral triangles.'+(n===3n?' This gives the octahedron.':''),
      end:'Keep the lower half of the '+original+'-gonal antiprism. The cut crosses '+compact(2n*n)+' edges and forms a regular '+polygon(n*2n)+'.',
      middle:'Keep the central third of the '+original+'-gonal antiprism. Each cut forms an equiangular '+polygon(n*2n)+' with alternating side lengths.'
    })[kind];
    $('inf-inventory').innerHTML='<div><span>Faces</span><span>Side lengths</span></div>'+rows.map(r=>
      '<div><span><i class="swatch" style="background:'+colors[r.role]+'"></i>'+compact(r.count)+' × '+r.text+'</span><span>'+r.lengths+'</span></div>').join('');
    $('inf-help').textContent='The parent has unit edges.'+(cut?' Select Tiles to see the three equilateral triangles in each Z.':'')+
      (mesh.overview?' Above n = 4,096 the viewer samples the rims. Belt shows one exact repeat.':'');
    history.replaceState(null,'',hash(kind,n));
  }
  function pick(m){render(m.kind,m.n);}
  function message(text){
    $('inf-error').textContent=text;
    $('inf-error').hidden=false;
  }
  function restore(){
    const input=location.hash;
    const parts=/^#(prism|antiprism|end|middle)-(\d+)$/.exec(input);
    const kind=parts?.[1],n=parts&&BigInt(parts[2]);
    if(parts&&valid(kind,n))render(kind,n);
    else{
      pick(available(kind)?.[0]||start);
      if(input)message(parts&&n>=3n?'This type falls outside the face filter. Showing the first match. Clear the filter to allow every n ≥ 3.':'Enter a whole number n ≥ 3.');
    }
    View.reset();
  }
  function step(delta,across){
    const {kind,n}=state;
    if(!matches){
      if(n+BigInt(delta)>=3n)render(kind,n+BigInt(delta));
      return;
    }
    const list=across?matches:available(kind);
    const m=list[list.findIndex(m=>m.n===n&&m.kind===kind)+delta];
    if(m)pick(m);
  }
  for(const {id,name:label} of kinds){
    const button=document.createElement('button'),choices=available(id);
    button.type='button';
    button.className='inf-family';
    button.dataset.kind=id;
    button.disabled=choices?.length===0;
    const caption=choices?choices.length+(choices.length===1?' match':' matches'):
      {prism:'Square belt',antiprism:'Triangle belt',end:'Lower half',middle:'Central third'}[id];
    button.innerHTML=preview(id,Number(choices?.[0]?.n||5))+'<span>'+label+'<small>'+caption+'</small></span>';
    button.onclick=()=>render(id,valid(id,state.n)?state.n:choices[0].n);
    $('inf-kinds').append(button);
  }
  $('allowed-n').onclick=e=>{
    if(e.target.dataset.n){
      render(state.kind,BigInt(e.target.dataset.n));
      $('allowed-n').querySelector('[aria-pressed="true"]').focus({preventScroll:true});
    }
  };
  $('choose-n').onsubmit=e=>{
    e.preventDefault();
    const raw=$('n').value.trim();
    const n=/^(?:\d+|\d{1,3}(?:,\d{3})+)$/.test(raw)?BigInt(raw.replaceAll(',','')):0n;
    if(valid(state.kind,n))render(state.kind,n);
    else{
      $('n').setAttribute('aria-invalid','true');
      message(n<3n?'Enter a whole number n ≥ 3.':'This value is excluded by Faces. Choose a matching number above or clear the filter.');
      $('n').focus();$('n').select();
    }
  };
  $('n').oninput=()=>{$('n').removeAttribute('aria-invalid');$('inf-error').hidden=true;};
  $('n').onfocus=()=>$('n').select();
  $('n').onkeydown=e=>{
    if(e.key==='Escape'){$('n').value=String(state.n);$('n').removeAttribute('aria-invalid');$('inf-error').hidden=true;}
    if(e.key==='ArrowUp'||e.key==='ArrowDown'){e.preventDefault();step(e.key==='ArrowUp'?1:-1,false);}
  };
  $('down').onclick=()=>step(-1,false);
  $('up').onclick=()=>step(1,false);
  $('prev').onclick=()=>step(-1,true);
  $('next').onclick=()=>step(1,true);
  $('random').hidden=!matches||matches.length<2;
  $('random').onclick=()=>pick(matches[Math.floor(Math.random()*matches.length)]);
  $('reset').onclick=()=>{View.switchTo(false);pick(start);View.reset();};
  $('reset').title=matches?'Return to the first match':'Return to the triangular prism';
  $('details').onclick=()=>{
    const {kind,n,mesh,rows,vef}=state;
    modal('Type data','<p><strong>'+name(kind)+'</strong> · <i>n</i> = '+n+'</p><p>Parent with unit edges. The two rims lie at heights '+
      heights[kind].join(' and ')+' as fractions of the full height.</p><dl>'+
      Object.entries(vef).map(([key,value])=>'<dt>'+key+'</dt><dd>'+value+'</dd>').join('')+'</dl><p>'+
      (mesh.overview?'The export gives the construction and exact counts. The sampled display vertices are omitted.':
      'The export includes vertex coordinates and face cycles numbered from zero. Each angle label k represents 180° − 360°/k.')+
      '</p><button class="bordered" id="export">'+AtlasUI.icon('download')+'Download JSON</button>');
    $('export').onclick=()=>{
      const data={family:kind,n,counts:vef,parent:kind==='prism'?'prism':'antiprism',parentEdge:1,
        heights:heights[kind],inventory:rows};
      if(!mesh.overview){
        data.vertices=mesh.vertices;
        data.faces=mesh.faces.map(({role,v,angles})=>({role,v,angles}));
      }
      const json=JSON.stringify(data,(_,v)=>typeof v==='bigint'?String(v):v,2);
      const a=document.createElement('a');
      a.href=URL.createObjectURL(new Blob([json],{type:'application/json'}));
      a.download='atlas-'+kind+'-'+String(n).slice(0,60)+'.json';
      a.click();setTimeout(()=>URL.revokeObjectURL(a.href),3000);
    };
  };
  window.addEventListener('hashchange',restore);
  restore();
})();
