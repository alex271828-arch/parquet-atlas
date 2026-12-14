// The same wheel numbering drives the browser, the graph and the 3D highlights.
const RotMap = (() => {
  const { $, plur } = AtlasUI;
  const orange = '#ed801c', pink = '#f26d91', purple = '#8061be';
  const node = i => i >= 30 ? (i===30 ? 'U' : 'L') : (i<25?'U':'L')+i%5;
  const pair = i => {
    const b = Math.floor(i/10), a = 20+5*b;
    return [a+i%5, i%10<5 ? 30+b : a+(i+1)%5];
  };
  const edge = i => pair(i).map(node).join('–');
  function describe(f) {
    if (f.node!=null) return (f.node>=30?'Pole ':'Rim ')+node(f.node);
    if (f.shift!=null) return 'Seam at '+node(f.shift)+(f.v.length===3?' · restored tip':'');
    if (f.kind==='join') return 'Belt';
    return (f.side?'Lower':'Upper')+' cap facet';
  }
  function legend(data,isMap,colors,swatch) {
    const { core }=data;
    const items = isMap ? [swatch('Closed','#879fb1','line'),swatch('Opened',orange,'line')] :
      ['upper','lower','facet','join'].filter(k => k==='join' ? core.word!=='00000' :
        k==='facet' || core.R.filter(i=>node(i).startsWith(k==='upper'?'U':'L')).length<6)
        .map(k=>swatch(...colors[k]));
    if (isMap && core.S.length) items.push(swatch('Shifted',purple,'ring'));
    if (core.R.length) items.push(swatch('Restored tip',pink,'tip'));
    if (!isMap && data.mask) items.push(swatch('Open · click to close',orange,'line'));
    return items.join('');
  }
  function wheel(core,mask,side,small=false,offset=0) {
    const cx=180+offset,cy=small?176:213,points={};
    for (let i=0;i<5;i++) {
      const t=i*Math.PI*2/5;
      points[20+side*5+i]=[cx+140*Math.sin(t),cy-140*Math.cos(t)];
    }
    points[30+side]=[cx,cy];
    let svg=small?'':'<text class="wheel-title" x="'+cx+'" y="20">'+(side?'Lower cap':'Upper cap')+'</text>';
    for (let i=side*10;i<(side+1)*10;i++) {
      const [a,b]=pair(i).map(j=>points[j]);
      const line='x1="'+a[0]+'" y1="'+a[1]+'" x2="'+b[0]+'" y2="'+b[1]+'"';
      const on=!!(mask&(1<<i)), live=!!(core.available&(1<<i));
      if (!live) continue;
      const desc=(on?'Close ':'Open ')+edge(i);
      const color= on?orange:small?'#b5cbd9':'#93aabd';
      const width=small?(on?20:8):(on?9:5);
      svg+='<g'+(small?'':' data-site="'+i+'" role="button" tabindex="0" aria-pressed="'+on+'" aria-label="'+desc+'"')+'>'+
        '<line '+line+' stroke="'+color+'" stroke-linecap="round" stroke-width="'+width+'"/>'+
        (small?'':'<line '+line+' stroke="transparent" stroke-width="42"/>'+
          '<circle cx="'+((a[0]+b[0])/2)+'" cy="'+((a[1]+b[1])/2)+'" r="18" fill="transparent"/>')+'</g>';
    }
    for (const [idx,[x,y]] of Object.entries(points)) {
      const v=+idx, restored=core.R.includes(v), shift=core.S.includes(v);
      const color=restored?pink:side?'#69d7be':'#82c8f1';
      const stroke=restored?'#9c365c':'#234c65';
      const eligible= !small && (v>=30 || restored || shift);
      const action=restored?'Return '+node(v)+' to a pentagon':'Restore '+node(v)+' to a tip';
      svg+='<g transform="translate('+x+' '+y+')"'+(eligible?' data-tip="'+v+'" role="button" aria-label="'+action+'" tabindex="0" aria-pressed="'+restored+'"':'')+'>';
      if (!small && shift) svg+='<circle r="29" stroke="'+purple+'" stroke-width="3.5" fill="none"/>';
      svg+='<circle r="'+(small?20:22)+'" stroke="'+stroke+'" stroke-width="'+(small?5:2)+'" fill="'+color+'"/>';
      if (!small) svg+='<text x="0" y="0">'+node(v)+'</text>';
      svg+='</g>';
    }
    return svg;
  }
  function miniature(core,mask) {
    return '<svg viewBox="0 0 720 330" aria-hidden="true">'+wheel(core,mask,0,true)+wheel(core,mask,1,true,360)+'</svg>';
  }
  function draw(data,edit) {
    const {core,mask,draft}=data;
    const graph=$('graph'), hint=$('mapHint'), old=document.activeElement?.dataset.site, oldTip=document.activeElement?.dataset.tip;
    const tall=matchMedia('(max-width:560px)').matches && innerHeight>innerWidth;
    const selected=draft??mask;
    const basic=draft!=null ? (data.blocked?'No pattern contains all these edits. Undo a change or revert.':
      'These changes need another contact. Continue editing or complete the pattern.') :
      'Select a line to edit a contact, or a pole, ring or pink tip to change a pentagon.';
    hint.textContent=basic;
    graph.setAttribute('viewBox',tall?'0 0 360 730':'0 0 720 374');
    graph.innerHTML=wheel(core,selected,0)+'<g transform="translate('+(tall?'0 365':'360 0')+')">'+wheel(core,selected,1)+'</g>';
    graph.querySelectorAll('[data-site],[data-tip]').forEach(g=>{
      const isTip=g.hasAttribute('data-tip');
      if (isTip && draft!=null) {
        g.removeAttribute('tabindex');
        g.removeAttribute('role');
        g.removeAttribute('aria-pressed');
        return;
      }
      const action=isTip ? ()=>data.toggleTip(+g.dataset.tip) : ()=>edit(+g.dataset.site);
      g.onmouseenter=g.onfocus=()=>{if (g.isConnected && draft==null) hint.textContent=g.getAttribute('aria-label');};
      g.onmouseleave=g.onblur=()=>{if (g.isConnected) hint.textContent=basic;};
      g.onclick=action;
      g.onkeydown=e=>{
        if (e.key===' ' || e.key==='Enter') {e.preventDefault();action();}
      };
    });
    if (old!=null) graph.querySelector('[data-site="'+old+'"]')?.focus({preventScroll:true});
    if (oldTip!=null) graph.querySelector('[data-tip="'+oldTip+'"]')?.focus({preventScroll:true});
    if (draft!=null) hint.textContent=basic;
    $('draft').hidden=draft==null;
  }
  return {tipColor:pink,tipStroke:"#762643",draw,legend,describe,miniature,edge,node,pair};
})();
