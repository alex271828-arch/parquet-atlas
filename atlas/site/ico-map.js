// The flat contact map and the cut thumbnails use the same twelve labels.
const IcoMap = (() => {
  'use strict';
  const {labels,edges} = IcoData;
  const { $,plur } = AtlasUI;
  const blue='#72b9e5', orange='#e67816', closed='#66869d', tipColor='#58d1b5', tipStroke='#176852';
  const node=i=>labels[i], edge=i=>edges[i].split('').join('–');
  const describe=f=>f.node!=null ? 'Cut at vertex '+node(f.node) : 'From triangle '+f.triangle;
  function legend({core,mask},map,colors,swatch) {
    const parts=[];
    if(core.cut) parts.push(swatch(map?'Cut':'Cut pentagon',blue,map?'tip':''));
    if(!map) parts.push(swatch('Original faces',colors.facet[1]));
    if(core.cut.length<12) parts.push(swatch('Uncut vertex',map?'white':tipColor,'tip'));
    if(map && core.contacts.length) parts.push(swatch('Closed',closed,'line'),swatch('Open',orange,'line'));
    if(!map && mask) parts.push(swatch('Open · click to close',orange,'line'));
    return parts.join('');
  }

  // Look through the centre of face 012. The back edges are dashed and
  // every projected vertex stays distinct, including those on the far side.
  const wire=IcoGeometry.points.map(([x,y,z])=>[80+Math.round(74*(y-x)/Math.SQRT2),
    80+Math.round(74*(x+y-2*z)/Math.sqrt(6)),x+y+z]);
  const path=(d,color,w,dash='')=>'<path d="'+d+'" fill="none" stroke="'+color+'" stroke-width="'+w+'" stroke-linecap="round" '+dash+'/>';
  function dot(x,y,r,fill,stroke,w) {
    return '<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+fill+'" stroke="'+stroke+'" stroke-width="'+w+'"/>';
  }
  const cage=edges.map(e=>{
    const [[a,b,p],[c,d,q]]=[...e].map(x=>wire[labels.indexOf(x)]);
    return path('M'+a+' '+b+'L'+c+' '+d,p+q<-.01?'#b8ccdb':'#6b90aa',p+q<-.01?1.7:2.3,p+q<-.01?'stroke-dasharray="4 5"':'');
  }).join('');
  function ico(cut) {
    return '<svg viewBox="0 0 160 160" aria-hidden="true">'+cage+wire.map(([x,y],i)=>cut.includes(node(i)) ?
      dot(x,y,8.5,'#177eb7','#fff',1.7) : dot(x,y,6,'#fff','#849fb1',2.4)).join('')+'</svg>';
  }
  // Schlegel diagram with face 012 outside. Bow the outer boundary to
  // leave enough room between each contact and the neighbouring sites.
  const positions=[[300,28],[31,418],[569,418],[158,314],[442,314],[300,137],
                   [445,180],[155,180],[300,380],[300,290],[366,211],[234,211]];
  const bends={'01':'Q38 66 ','02':'Q562 66 ','12':'Q300 483 '};
  const paths=edges.map(([a,b])=>'M'+positions[labels.indexOf(a)].join(' ')+(bends[a+b]||'L')+positions[labels.indexOf(b)].join(' '));
  const group=(key,text,on,body)=>'<g data-key="'+key+'" role="button" tabindex="0" aria-pressed="'+!!on+
    '" aria-label="'+text+'">'+body+'</g>';
  function diagram(core,mask,small=false,locked=false) {
    let lines='',nodes='';
    edges.forEach((e,i)=>{
      const possible=core.contacts.includes(e), on=!!(mask & (1<<i));
      const d=paths[i];
      let line=path(d,on?orange:possible?closed:'#cbd8e2',small?(on?15:possible?7:4):(on?8:possible?4.5:2.5),
        possible?'':'stroke-dasharray="7 7"');
      if (!small && possible) {
        const side=core.P?.includes(e)?' · Group P':core.N?.includes(e)?' · Group N':'';
        line=group('e'+i,(on?'Close ':'Open ')+edge(i)+side,on,line+path(d,'transparent',36));
      }
      lines+=line;
    });
    positions.forEach(([x,y],i)=>{
      const name=node(i),on=core.cut.includes(name);
      let body=dot(x,y,small?19:23,on?blue:'#ffffff',on?'#135a89':'#7a94a6',small?4:2.6);
      if(!small) body+='<text x="'+x+'" y="'+y+'">'+name+'</text>';
      nodes+=small||locked?body:group('v'+i,(on?'Restore vertex ':'Cut vertex ')+name,on,body);
    });
    return lines+nodes;
  }
  const miniature=(core,mask)=>'<svg viewBox="0 0 600 478" aria-hidden="true">'+diagram(core,mask,true)+'</svg>';
  function draw(data,edit) {
    const {core,mask,draft}=data, graph=$('graph'), hint=$('mapHint'), prev=document.activeElement?.dataset.key;
    const basic=draft!=null ? (data.blocked?'These edits conflict. Change a line or revert.':'These edits need another change. Continue editing or complete the pattern.') :
      'Select a vertex to cut or restore it. Select a solid line to open or close a contact.';
    hint.textContent=basic;
    graph.setAttribute('viewBox','0 0 600 478');
    graph.innerHTML=diagram(core,draft??mask,false,draft!=null);
    graph.querySelectorAll('[data-key]').forEach(el=>{
      const key=el.dataset.key, i=+key.slice(1);
      const action=()=>key[0]==='v'?data.toggleCut(i):edit(i);
      el.onclick=action;
      el.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();action();}};
      el.onmouseenter=el.onfocus=()=>{if (el.isConnected) hint.textContent=el.getAttribute('aria-label');};
      el.onmouseleave=el.onblur=()=>{if (el.isConnected) hint.textContent=basic;};
    });
    if (prev) graph.querySelector('[data-key="'+prev+'"]')?.focus({preventScroll:true});
    if (draft!=null) hint.textContent=basic;
  }
  return {tipColor,tipLabel:'Uncut vertex',tipStroke,node,edge,describe,legend,draw,ico,miniature,
    layout:{path,dot,group,positions,paths}};
})();
