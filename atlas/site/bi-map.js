// A single planar view of the icosahedron for the three sets S, M and O.
// A curved boundary separates the contacts along the outer triangle.
const BiMap=(()=>{
  'use strict';
  const {$}=AtlasUI;
  const {edges}=IcoData;
  const {node,edge,tipColor,tipStroke}=IcoMap;
  const {path,dot,group,positions,paths}=IcoMap.layout;
  const blue='#72b9e5', coral='#e77d81', wine='#963b55', orange='#ed801c', closed='#66869d';
  function legend({core,mask},map,colors,swatch) {
    const list=[];
    if (core.cut) list.push(swatch(map?'Cut':'Cut pentagon',blue,map?'tip':''));
    if (!map) list.push(swatch('Original faces',colors.facet[1]));
    list.push(swatch('Bevel',coral));
    if (core.cut.length+core.bevels.length*2<12)
      list.push(swatch('Free tip',map?'white':tipColor,'tip'));
    if (map && core.contacts.length) list.push(swatch('Closed',closed,'line'),swatch('Open',orange,'line'));
    if (!map && mask) list.push(swatch('Open · click to close',orange,'line'));
    return list.join('');
  }
  function describe(f) {
    return f.bevel==null?IcoMap.describe(f):'Rectangular bevel '+edge(f.bevel);
  }
  function diagram(core,mask,mode,options=0) {
    const live=mode==='edit', small=mode==='small', labelled=!small, nodes=[], lines=[];
    const used=core.bevels.join('');
    edges.forEach((e,i)=>{
      const d=paths[i], on=!!(mask&(1<<i)), chosen=core.bevels.includes(e);
      const contact=core.contacts.includes(e), possible=!!(options&(1<<i));
      let mark='',action='',text='';
      if (chosen) {
        mark=path(d,wine,small?27:18)+path(d,coral,small?19:13);
        if (live) {
          action='b';
          text=(core.bevels.length>1?'Remove bevel ':'Remove last bevel ')+edge(i);
        }
      } else if (contact) {
        const tag=mode==='labels' && (core.P.includes(e)?(core.N.length?'P':'R'):core.N.includes(e)?'N':'');
        mark=path(d,on?orange:closed,small?(on?16:7):(on?9:4.5),tag?'data-group="'+tag+'"':'');
        if (live || mode==='draft') {
          action='e';
          text=(on?'Close ':'Open ')+edge(i);
          if (core.P.includes(e)) text+=core.rule==='required'?' · required group':' · Group P';
          if (core.N.includes(e)) text+=' · Group N';
        }
      } else if (possible && live) {
        mark=path(d,'#b7808e',3.3,'stroke-dasharray="8 7"');
        action='b';
        text='Place bevel '+edge(i);
      } else {
        mark=path(d,'#cfdee8',small?4:2.5);
      }
      lines.push(action?group(action+i,text,on||chosen,mark+path(d,'transparent',34)):mark);
    });
    positions.forEach(([x,y],i)=>{
      const v=node(i), cut=core.cut.includes(v), paired=used.includes(v);
      let body=dot(x,y,small?19:24,cut?blue:paired?'#ffc5c4':'#fff',
        cut?'#135a89':paired?wine:'#7a94a6',small?4.5:2.5);
      if (labelled) body+='<text x="'+x+'" y="'+y+'">'+v+'</text>';
      nodes.push(live?group('v'+i,(cut?'Restore vertex ':'Cut vertex ')+v,cut,body):body);
    });
    return lines.join('')+nodes.join('');
  }
  const miniature=(core,mask=0,labels=false)=>'<svg class="host-diagram" viewBox="0 0 600 468" aria-hidden="true">'+
    diagram(core,mask,labels?'labels':'small')+'</svg>';
  function labelGroups(svg) {
    for (const curve of svg.querySelectorAll('path[data-group]')) {
      const {x,y}=curve.getPointAtLength(curve.getTotalLength()/2);
      svg.insertAdjacentHTML('beforeend','<g class="group-tag '+curve.dataset.group+'">'+
        dot(x,y,18,'currentColor','white',2)+'<text x="'+x+'" y="'+y+'">'+curve.dataset.group+'</text></g>');
    }
  }
  function draw(data,edit) {
    const {core,mask,draft}=data, graph=$('graph'), hint=$('mapHint');
    const prev=document.activeElement?.dataset.key;
    const options=draft==null?data.bevelOptions(core.cut):0;
    const canAdd=options & ~BiIndex.maskOf(core.bevels);
    const basic=draft!=null?(data.blocked?'These edits conflict. Change a contact or revert.':
      'This pattern is incomplete. Continue editing or accept the suggested changes.'):
      'Select a vertex to cut or restore it. '+(canAdd?'Bevel a dashed edge. ':'')+
      (core.contacts.length?'Toggle a gray or orange contact.':'Select a coral bar to remove a bevel.');
    hint.textContent=basic;
    graph.setAttribute('viewBox','0 0 600 470');
    graph.innerHTML=diagram(core,draft??mask,draft==null?'edit':'draft',options);
    const actions={v:data.toggleCut,b:data.toggleBevel,e:edit};
    graph.querySelectorAll('[data-key]').forEach(el=>{
      const key=el.dataset.key;
      const action=()=>actions[key[0]](+key.slice(1));
      el.onclick=action;
      el.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();action();}};
      el.onmouseenter=el.onfocus=()=>{if (el.isConnected) hint.textContent=el.getAttribute('aria-label');};
      el.onmouseleave=el.onblur=()=>{if (el.isConnected) hint.textContent=basic;};
      if (key===prev) el.focus({preventScroll:true});
    });
    if (draft!=null) hint.textContent=basic;
  }
  return {node,edge,tipColor,tipLabel:'Free tip',tipStroke,describe,legend,miniature,labelGroups,draw};
})();
