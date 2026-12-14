// The two wheels show the parent positions. Panel pairs are contacts,
// restored pairs are potential rectangle sites, and mixed edges are inert.
const BrMap = (() => {
  'use strict';
  const { $ }=AtlasUI;
  const { node, pair, edge }=RotMap;
  const coral='#e77d81', rose='#fac5d0', wine='#953956', violet='#8061be';
  const orange='#ed801c', closed='#7c99ae';
  const eligible=core=>Array.from({length:20},(_,i)=>i)
    .filter(i=>pair(i).every(v=>core.R.includes(v)));
  function describe(f) {
    return f.bevel!=null ? 'Rectangular bevel '+edge(f.bevel) : RotMap.describe(f);
  }
  function legend({core,mask},map,colors,swatch) {
    const items=[];
    if (map) {
      items.push(swatch('Bevel',coral));
      if (eligible(core).length>core.bevels.length)
        items.push(swatch('Bevel option','repeating-linear-gradient(90deg,'+wine+' 0 5px,transparent 5px 7px)','line'));
      if (core.available) items.push(swatch('Closed',closed,'line'),swatch('Open',orange,'line'));
      if (core.S.length) items.push(swatch('Shifted',violet,'ring'));
    } else {
      if (core.R.filter(i=>node(i)[0]==='U').length<6) items.push(swatch(...colors.upper));
      if (core.R.filter(i=>node(i)[0]==='L').length<6) items.push(swatch(...colors.lower));
      items.push(swatch(...colors.facet),swatch(...colors.join),swatch('Bevel',coral));
    }
    if (core.R.length>core.bevels.length*2) items.push(swatch('Free tip',rose,'tip'));
    if (!map && mask) items.push(swatch('Open · click to close',orange,'line'));
    return items.join('');
  }

  // Centre each hit target on its segment, leaving room for the labelled
  // positions at both ends. Markup follows the same numbering at every size.
  function wheel(core,mask,side,small,actions={},labelled=false) {
    const cx=180, cy=small?176:213, points=new Map();
    for (let i=0;i<5;i++) {
      const a=i*2*Math.PI/5;
      points.set(20+5*side+i,[cx+140*Math.sin(a),cy-140*Math.cos(a)]);
    }
    points.set(30+side,[cx,cy]);
    const bevels=core.bevels||[], used=bevels.flatMap(pair);
    let svg=small?'':'<text class="wheel-title" x="'+cx+'" y="20">'+(side?'Lower':'Upper')+' cap</text>';
    function button(kind,i,on,hint) {
      return ' data-'+kind+'="'+i+'" role="button" tabindex="0" aria-pressed="'+on+'" aria-label="'+hint+'"';
    }
    for (let i=side*10;i<side*10+10;i++) {
      const ids=pair(i), [[x,y],[u,v]]=ids.map(p=>points.get(p));
      const length=Math.hypot(u-x,v-y);
      const transform='translate('+((x+u)/2)+' '+((y+v)/2)+') rotate('+(Math.atan2(v-y,u-x)*180/Math.PI)+')';
      const line=(stroke,width,dash='')=>'<path d="M'+(-length/2)+' 0H'+(length/2)+'" stroke="'+stroke+
        '" stroke-width="'+width+'" stroke-linecap="round"'+(dash?' stroke-dasharray="'+dash+'"':'')+'/>';
      let attrs='', mark='';
      if (core.available & (1<<i)) {
        const open=!!(mask & (1<<i));
        mark=line(open?orange:small?'#abc2d2':closed,small?(open?21:9):(open?9:5));
        if (!small) attrs=button('site',i,open,(open?'Close ':'Open ')+edge(i));
      } else if (ids.every(p=>core.R.includes(p))) {
        const selected=bevels.includes(i);
        if (selected) {
          const h=small?32:20;
          mark='<rect x="'+(-length/2)+'" y="'+(-h/2)+'" width="'+length+'" height="'+h+
            '" fill="'+coral+'" stroke="'+wine+'" stroke-width="'+(small?4:2.4)+'"/>';
        } else if (small || actions.toggleBevel) {
          mark=line(small?'#be7b8b':wine,small?8:4.5,small?'10 16':'9 10');
        }
        if (!small && actions.toggleBevel) {
          const conflicts=bevels.filter(j=>pair(j).some(v=>ids.includes(v)));
          const hint=selected ? (bevels.length===1 ? 'Change the last bevel ' : 'Remove bevel ')+edge(i) :
            conflicts.length ? 'Replace '+conflicts.map(edge).join(' and ')+' with '+edge(i) : 'Add bevel '+edge(i);
          attrs=button('bevel',i,selected,hint);
        }
      } else if (!small) {
        mark=line('#d4e1ea',2);
      }
      if (mark) svg+='<g transform="'+transform+'"'+attrs+'>'+mark+
        (attrs?'<rect x="'+(20-length/2)+'" y="-22" width="'+(length-40)+'" height="44" fill="transparent"/>':'')+'</g>';
    }
    for (const [v,[x,y]] of points) {
      const paired=used.includes(v), tip=core.R.includes(v), shifted=core.S.includes(v);
      const fill=paired?'#f8a9a9':tip?rose:side?'#69d7be':'#82c8f1';
      const canChange=!small && actions.toggleTip && !paired && (v>=30 || tip || shifted);
      const title=tip?'Return '+node(v)+' to a pentagon':'Restore '+node(v)+' to a tip';
      svg+='<g transform="translate('+x+' '+y+')"'+(canChange?button('tip',v,tip,title):'')+'>';
      if (shifted) svg+='<circle r="'+(labelled?37:29)+'" stroke="'+violet+'" stroke-width="'+(small?6:3.5)+'" fill="none"/>';
      svg+='<circle r="'+(labelled?30:small?20:22)+'" fill="'+fill+'" stroke="'+(tip?wine:'#234c65')+
        '" stroke-width="'+(small?5:2.2)+'"/>';
      if (!small) svg+='<text x="0" y="0">'+node(v)+'</text>';
      if (labelled) svg+='<text x="0" y="1" text-anchor="middle" dominant-baseline="central" font-size="39" font-weight="600" fill="#143047">'+(v>=30?node(v):v%5)+'</text>';
      svg+='</g>';
    }
    return svg;
  }
  function miniature(core,mask=0,labelled=false) {
    return '<svg viewBox="'+(labelled?'-4 -6 728 344':'0 0 720 332')+'" aria-hidden="true">'+wheel(core,mask,0,true,{},labelled)+
      '<g transform="translate(360 0)">'+wheel(core,mask,1,true,{},labelled)+'</g></svg>';
  }
  function draw(data,edit) {
    const {core,mask,draft}=data;
    const graph=$('graph'), hint=$('mapHint'), old=document.activeElement?.dataset;
    const tall=matchMedia('(max-width:560px)').matches && innerHeight>innerWidth;
    const selected=draft??mask, actions=draft==null?data:{};
    const basic=draft!=null ? (data.blocked?'These edits conflict. Change a contact or revert.':
      'Another contact must change. Keep editing or complete the pattern.') :
      'Edit bevels on coral bars'+(eligible(core).length>core.bevels.length?' or dashes':'')+
      '. Edit contacts on gray or orange lines.';
    hint.textContent=basic;
    graph.setAttribute('viewBox',tall?'0 0 360 730':'0 0 720 374');
    graph.innerHTML=wheel(core,selected,0,false,actions)+'<g transform="translate('+(tall?'0 365':'360 0')+')">'+
      wheel(core,selected,1,false,actions)+'</g>';
    for (const [kind,action] of [['site',edit],['bevel',actions.toggleBevel],['tip',actions.toggleTip]]) {
      if (!action) continue;
      graph.querySelectorAll('[data-'+kind+']').forEach(g=>{
        const index=g.dataset[kind];
        g.onmouseenter=g.onfocus=()=>{if (g.isConnected && draft==null) hint.textContent=g.getAttribute('aria-label');};
        g.onmouseleave=g.onblur=()=>{if (g.isConnected) hint.textContent=basic;};
        g.onclick=()=>action(+index);
        g.onkeydown=e=>{
          if (e.key===' ' || e.key==='Enter') {e.preventDefault();action(+index);}
        };
        if (old?.[kind]===index) g.focus({preventScroll:true});
      });
    }
    $('draft').hidden=draft==null;
  }
  return {...RotMap,tipLabel:'Free tip',tipColor:rose,tipStroke:wine,legend,draw,describe,miniature,eligible};
})();
