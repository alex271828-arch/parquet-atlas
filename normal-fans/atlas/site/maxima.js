// Navigation among constructions, reflection regions and aligned domino moves.
// The selection here is a preview until the visitor opens a fan in the Atlas.
(() => {
  'use strict';
  const $=id=>document.getElementById(id);
  const families=[
    ['Pentagonal bipyramid','Necklaces and belts',110],
    ['Polar caps','Four belt rules',125],
    ['Icosahedral cuts','One or two H₃ frames',43],
    ['Vertex exchanges','Octahedron or icosahedron',131],
    ['Reflected regions','Seven lunes and a fork',10],
    ['Six disks','Fourfold centres',33],
    ['Prism attachments','Two tapered blocks',2],
    ['Snub solids','Cube and dodecahedron',29],
    ['Shortened rims','Prism and slab',141]
  ];
  const symmetry=[
    ['Asymmetric','Identity only',22],['Hemisphere','One mirror',64],
    ['Lune','Two to five meridians',115],['Triangle','Three or more mirrors',120],
    ['Rotations only','No mirror',12]
  ];
  const belts=['Quadrilaterals','Pentagons','Split rims','High pole'];
  const code=i=>'M'+String(i).padStart(3,'0');
  const count=(n,unit)=>n.toLocaleString('en-US')+' '+unit+(n===1?'':'s');
  const identity=[[1,0,0],[0,1,0],[0,0,1]];
  const {x,f,ind,roots,arrows}=PPMaxima;
  const ids=Object.keys(x).map(Number);
  const regions=symmetry.map((_,j)=>ids.filter(i=>x[i].sym===j));
  const components=new Map(roots.map(r=>[r,ids.filter(i=>x[i].root===r)
    .sort((a,b)=>x[a].depth-x[b].depth||b-a)]));
  const rootOption=r=>new Option(code(r)+(x[r].b?' · '+x[r].b:'')+' ('+components.get(r).length+')',r);
  const beltIndex=i=>'QPSD'.indexOf(x[i].polar[3]);

  window.MaximaBrowser=function(hosts,listAll,openHost){
    const host=i=>hosts[code(i)];
    const tabs=$('fanTabs'),gallery=$('fanGallery'),detail=$('fanDetail'),items=$('fanItems');
    const subgroup=$('fanSubgroup'),start=$('fanRoot'),preview=$('fanPreview'),links=$('fanLinks');
    let mode,group,selection,members,frame,drag;
    const placements=new Map();
    const domino=()=>mode==='dominoes';
    const names=()=>mode==='families'?families:symmetry;
    const groups=()=>mode==='families'?f:regions;
    const pageSize=9;
    start.replaceChildren(...roots.map(rootOption));

    function draw(canvas,i,large=false){
      const h=host(i),marked=domino()?(placements.get(i)||x[i]):null;
      const camera=large?frame:domino()?identity:PPDraw.thumbFrame;
      PPDraw.thumbnail(canvas,h,h.active,camera,marked,large);
    }
    function alignNeighbours(i){
      // Choose symmetric representatives extending this exact placement.
      // Keep the preceding one so that the reverse move restores it verbatim.
      const current=placements.get(i)||x[i];
      for(const [key,v] of Object.entries(current.moves)){
        const dest=Number(key);
        if(dest!==selection)placements.set(dest,v?x[dest].variants[v-1]:x[dest]);
      }
    }
    function drawPreview(){
      if(selection&&!detail.hidden&&!$('fanExplore').hidden)draw(preview,selection,true);
    }
    function reset(){
      frame=domino()?identity:PPDraw.thumbFrame;
      drawPreview();
    }
    function turn(dx,dy){
      frame=Geometry.spin(frame,dx,dy);
      drawPreview();
    }
    new ResizeObserver(drawPreview).observe(preview);
    preview.onpointerdown=e=>{
      if(e.button!==0||drag)return;
      preview.setPointerCapture(e.pointerId);
      drag=e;
    };
    preview.onpointermove=e=>{
      if(drag?.pointerId!==e.pointerId)return;
      const scale=Math.PI/preview.clientHeight;
      turn((e.clientX-drag.clientX)*scale,(drag.clientY-e.clientY)*scale);
      drag=e;
    };
    preview.onlostpointercapture=()=>{drag=null;};
    preview.onkeydown=e=>{
      const d={ArrowLeft:[-1,0],ArrowRight:[1,0],ArrowUp:[0,1],ArrowDown:[0,-1]}[e.key];
      if(d){e.preventDefault();turn(d[0]*.18,d[1]*.18);}
      if(e.key==='Home'){e.preventDefault();reset();}
    };
    $('flipFan').onclick=()=>turn(Math.PI,0);
    $('resetFan').onclick=reset;
    $('openFan').onclick=()=>openHost(host(selection));

    function card(fields,html,action){
      const button=document.createElement('button');
      Object.assign(button.dataset,fields);
      button.innerHTML='<canvas aria-hidden="true"></canvas>'+html;
      button.onclick=action;
      return button;
    }
    function overview(){
      const cards=names().map(([name,description],j)=>card({group:j},
        '<span><small>'+count(groups()[j].length,'fan')+'</small><strong>'+name+
        '</strong><span>'+description+'</span></span>',()=>show(mode,j)));
      gallery.replaceChildren(...cards);
      cards.forEach((el,j)=>draw(el.firstChild,names()[j][2]));
    }
    function label(i){
      const z=x[i];
      if(domino())return i===group?'Start':z.depth===1?'1 domino':z.depth+' dominoes';
      if(mode==='symmetry')return count(z.orbits,'orbit');
      if(group===0)return z.b;
      if(group===1)return belts[beltIndex(i)];
      if(group===2)return z.fr===1?'One frame':'Two frames';
      return host(i).name||count(host(i).stats[0],'chamber');
    }
    function link(text,field,value,action,title){
      const el=document.createElement('button');
      el.dataset[field]=value;el.textContent=text;el.onclick=action;
      if(title){el.title=title;el.setAttribute('aria-label',title);}
      links.append(el);
    }
    function info(){
      const i=selection,z=x[i],h=host(i);
      $('fanSelected').textContent=h.code+(h.name?' · '+h.name:'');
      $('openFan').textContent='Open '+h.code+' →';
      preview.setAttribute('aria-label',h.code+' spherical fan. Drag or use the arrow keys to rotate.');
      drawPreview();
      $('fanChanges').hidden=!domino()||!z.depth;
      const notes=[z.b?'Necklace '+z.b:'',z.polar?'Polar belt '+z.polar:'',
        z.fr?count(z.cuts,'marked node'):'',ind.includes(i)?'Indecomposable':''].filter(Boolean);
      $('fanFacts').innerHTML='<strong>'+(z.mirrors?count(z.mirrors,'mirror'):symmetry[z.sym][0])+
        ' · '+count(h.stats[0],'chamber')+'</strong><div>'+count(z.orbits,'chamber orbit')+' · '+
        count(h.routes.length,'core')+'</div><div>'+notes.join(' · ')+'</div>';
      links.replaceChildren();
      if(domino()){
        for(const [a,b] of arrows){
          if(a!==i&&b!==i)continue;
          const next=a===i?b:a;
          link((a===i?'+ ':'− ')+code(next),'move',next,()=>select(next,true),
            (a===i?'Add':'Undo')+' one domino to reach '+code(next));
        }
      }
      for(const j of z.f){
        if(mode!=='families'||group!==j)link(families[j][0]+' ↗','family',j,()=>show('families',j,i));
      }
      if(mode!=='symmetry')link(symmetry[z.sym][0]+' ↗','symmetry',z.sym,()=>show('symmetry',z.sym,i));
      if(!domino()&&z.root)link('Dominoes from '+code(z.root)+' ↗','domino',z.root,()=>show('dominoes',z.root,i));
    }
    function select(i,focus=false){
      if(domino()&&i!==selection)alignNeighbours(i);
      selection=i;
      const offset=Math.floor(members.indexOf(i)/pageSize)*pageSize;
      const visible=members.slice(offset,offset+pageSize);
      const changed=Number(items.firstElementChild?.dataset.pick)!==visible[0];
      if(changed){
        const cards=visible.map(k=>card({pick:k},'<strong>'+code(k)+'</strong><small>'+label(k)+'</small>',()=>select(k)));
        items.replaceChildren(...cards);
      }
      for(const btn of items.children){
        const id=+btn.dataset.pick;
        if(changed||domino())draw(btn.firstChild,id);
        btn.setAttribute('aria-pressed',String(id===i));
      }
      $('fanPager').hidden=members.length<=pageSize;
      $('fanRange').textContent=(offset+1)+'–'+(offset+visible.length)+' of '+members.length;
      $('fanPrev').disabled=!offset;
      $('fanNext').disabled=offset+pageSize>=members.length;
      $('fanPrev').onclick=()=>select(members[offset-pageSize],true);
      $('fanNext').onclick=()=>select(members[offset+pageSize],true);
      info();
      if(focus)items.querySelector('[aria-pressed=true]').focus({preventScroll:true});
    }
    function filter(fan){
      if(domino())members=components.get(group);
      else members=groups()[group];
      const sub=+subgroup.value;
      if(mode==='families'&&group===0){
        const other=f[0].filter(i=>!x[i].root);
        members=sub===-1?other:sub?components.get(sub):roots.slice(2).flatMap(r=>components.get(r)).concat(other);
      }
      if(mode==='families'&&group===1&&sub)members=members.filter(i=>beltIndex(i)===sub-1);
      $('fanCount').textContent=count(members.length,'fan');
      items.replaceChildren();
      select(fan||members[domino()?1:0]);
    }
    function collection(fan){
      $('fanBack').hidden=domino();
      $('fanBack').textContent=mode==='families'?'‹ Families':'‹ Symmetry';
      $('fanGroup').textContent=domino()?'Starting fan':names()[group][0];
      start.hidden=!domino();
      if(domino())start.value=group;
      subgroup.hidden=mode!=='families'||group>1;
      if(!subgroup.hidden){
        const necklaces=group===0;
        subgroup.setAttribute('aria-label',necklaces?'Starting necklace':'Polar belt');
        if(necklaces)subgroup.replaceChildren(new Option('All necklaces',0),...roots.slice(2).map(rootOption),
          new Option('Other belts ('+f[0].filter(i=>!x[i].root).length+')',-1));
        else subgroup.replaceChildren(new Option('All belts',0),...belts.map((s,i)=>new Option(s,i+1)));
        if(fan)subgroup.value=necklaces?(x[fan].root||-1):beltIndex(fan)+1;
      }
      selection=0;
      placements.clear();
      frame=domino()?identity:PPDraw.thumbFrame;
      filter(fan);
    }
    function show(view,g=-1,fan=0){
      mode=view;group=domino()&&g===-1?roots[0]:g;
      const all=mode==='all';
      for(const b of tabs.children)b.setAttribute('aria-pressed',String(b.dataset.view===mode));
      $('fanExplore').hidden=all;$('fanAll').hidden=!all;
      $('fanDialog').scrollTop=$('fanExplore').scrollTop=0;
      $('fanNote').textContent='';
      if(all){listAll();return;}
      $('fanSearch').value='';
      gallery.hidden=group!==-1;
      detail.hidden=!gallery.hidden;
      if(mode==='families'){
        $('fanN').textContent='9 constructions · 141 distinct fans';
        $('fanNote').textContent='6 fans belong to two families';
      }else if(mode==='symmetry'){
        $('fanN').textContent='83 with mirrors · 8 with rotations only · 50 asymmetric';
        $('fanNote').textContent='Grouped by reflection region';
      }else{
        $('fanN').textContent='10 starting fans · 78 maxima · '+arrows.length+' moves';
        $('fanNote').textContent='Changes from '+code(group);
      }
      if(group===-1)overview();else collection(fan);
    }
    for(const b of tabs.children)b.onclick=()=>show(b.dataset.view);
    $('fanBack').onclick=()=>{const j=group;show(mode);gallery.children[j].focus({preventScroll:true});};
    start.onchange=()=>show('dominoes',+start.value);
    subgroup.onchange=()=>filter();
    $('fanSearch').oninput=()=>show('all');
    function open(compatibleOnly,choices){
      tabs.hidden=compatibleOnly;
      show(compatibleOnly||choices?'all':'families');
    }
    function familyLink(i){
      const j=x[i].f[0],button=document.createElement('button');
      button.className='fanFamilyLink';
      button.textContent=families[j][0]+(x[i].f.length>1?' +1':'')+' ↗';
      button.title='Preview '+code(i)+' in '+x[i].f.map(n=>families[n][0]).join(' and ');
      button.setAttribute('aria-label',button.title);
      button.onclick=()=>show('families',j,i);
      return button;
    }
    return {open,familyLink};
  };
})();
