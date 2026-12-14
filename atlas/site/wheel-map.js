const WheelMap=(()=>{
  'use strict';
  const {available}=Wheels;
  const colors={Hub:'#51c8ac',Pentagon:'#79bdeb',Rectangle:'#baa7eb','Mixed angles':'#ffdb9f',
    Triangle:'#deedf6',Hexagon:'#c2dae9',Decagon:'#9db3d8','20-gon':'#9db3d8',Tip:'#f48b94'};
  const category=(w,i)=>i===0?'Hub':w.some(x=>x!==w[0])?'Mixed angles':
    ({3:'Triangle',4:'Rectangle',5:'Pentagon',6:'Hexagon',10:'Decagon',20:'20-gon'})[w[0]];
  const angles=w=>w.map(k=>(180-360/k)+'°').join(' ');
  const description=(w,i)=>category(w,i)+' · '+(w.every(k=>k===w[0])?w.length+' × '+(180-360/w[0])+'°':angles(w));
  const round=n=>+n.toFixed(2);
  const circle=([x,y],r,attr)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" '+attr+'/>';
  const poly=(points,attr)=>'<polygon points="'+points.join(' ')+'" '+attr+'/>';
  const label=([x,y],v)=>'<text x="'+x+'" y="'+y+'">'+v+'</text>';
  const mean=ps=>[0,1].map(i=>round(ps.reduce((s,p)=>s+p[i],0)/ps.length));
  const step=([x,y],[u,v],n)=>{const d=Math.hypot(u-x,v-y)||1;return [round(x+n*(u-x)/d),round(y+n*(v-y)/d)];};
  const line=([x,y],[u,v],attr)=>'<line x1="'+x+'" y1="'+y+'" x2="'+u+'" y2="'+v+'" '+attr+'/>';
  function group(key,desc,html,enabled,interactive){
    if(!interactive)return html;
    return '<g data-key="'+key+'" data-hint="'+desc+'"'+(enabled?' role="button" tabindex="0" aria-label="'+desc+'"':'')+'>'+html+'</g>';
  }
  function hint(t,i,tips){
    const name=t.labels[i];
    if(t.required>>i&1)return 'Tip '+name+' is required on this template.';
    if(!(t.allowed>>i&1))return name+' stays a pentagon on this template.';
    return (tips>>i&1?'Bring back '+(name==='Q'?'square ':'pentagon '):'Restore tip ')+name;
  }
  function anatomy(t,tips=0,open=0,interactive=false){
    const rings=t.faces.map(([v])=>v.map(i=>t.xy[i]));
    const centers=t.nodes.map(i=>mean(rings[i]));
    const free=available(t,tips);
    let h='', letters='',marks='';
    const order=[t.outer,...t.faces.map((_,i)=>i).filter(i=>i!==t.outer)];
    for(const f of order){
      const [,word]=t.faces[f],i=t.nodes.indexOf(f), ring=rings[f], center=mean(ring);
      const tip=i>=0 && (tips>>i&1), name=category(word,i);
      const fill=tip?colors.Tip:colors[name];
      const outer=f===t.outer;
      const title=i<0?(outer?'Exterior · ':'')+description(word,i):hint(t,i,tips);
      const points=outer?ring.map(p=>step(p,center,-25)):ring;
      let shape=poly(points,'fill="'+fill+'" class="facet'+(outer?' outside':'')+'"');
      if(name==='Mixed angles'){
        word.forEach((k,j)=>{
          if(k===3)shape+=circle(step(ring[j],center,outer?-12:13),4.1,'fill="#9a601f" stroke="none"');
        });
      }
      h+=group('f'+f,title,shape,i>=0&&((t.allowed^t.required)>>i&1),interactive);
      if(i>=0) {
        const pos=centers[i];
        if(interactive&&((t.allowed^t.required)>>i&1))
          letters+=circle(pos,23,tip?'fill="#fff5f5" stroke="#a73450" stroke-width="3"':'fill="#ffffffc9" stroke="#215675" stroke-width="2.5"');
        letters+=label(pos,t.labels[i]);
      }
    }
    t.points.forEach((v,e)=>{
      const pos=t.xy[v], on=open>>e&1;
      if(!(free>>e&1))return;
      const ends=t.edges[e].map(i=>step(pos,centers[i],20));
      const icon=on?
        line(...ends,'stroke="#713c14" stroke-width="17"')+line(...ends,'stroke="#ff992c" stroke-width="10"'):
        circle(pos,12,'fill="white" stroke="#204764" stroke-width="4.5"');
      marks+=group('e'+e,(on?'Close ':'Open ')+t.names[e],icon+circle(pos,27,'fill="transparent"'),true,interactive);
    });
    return h+'<g pointer-events="none">'+letters+'</g>'+marks;
  }
  function graph(t,tips=0,open=0,interactive=false,mini=false){
    const positions=[[300,300]];
    for(let i=0;i<5;i++){
      const a=i*Math.PI*2/5;
      positions.push([round(300+234*Math.sin(a)),round(300-234*Math.cos(a))]);
    }
    if(t.labels.includes('F')){
      positions.push([300+386*Math.sin(7*Math.PI/5),300-386*Math.cos(7*Math.PI/5)]);
      for(const p of positions){p[0]=round(p[0]*.87+117);p[1]=round(p[1]*.87+42);}
    }else if(t.labels.includes('Q'))positions.push([77,83]);
    let h='';
    const free=available(t,tips);
    t.edges.forEach(([i,j],e)=>{
      const a=positions[i],b=positions[j], on=open>>e&1, off=!(free>>e&1);
      const content=line(a,b,'stroke="'+(off?'#b7cad4':on?'#f68c26':'#557993')+'" stroke-width="'+(mini?24:off?4:on?14:7)+'" '+(off?'stroke-dasharray="9 12"':''));
      const desc=t.names[e];
      h+=group('e'+e,off?desc+' is unavailable beside a tip.':(on?'Close ':'Open ')+desc,
        content+(interactive?line(a,b,'stroke="transparent" stroke-width="44"'):''),!off,interactive);
    });
    positions.forEach((p,i)=>{
      const tip=tips>>i&1, color=tip?colors.Tip:i===0?colors.Hub:t.labels[i]==='Q'?colors.Rectangle:colors.Pentagon;
      const shape=circle(p,mini?47:40,'fill="'+color+'" stroke="#214560" stroke-width="'+(mini?12:3.5)+'"');
      const can=(t.allowed^t.required)>>i&1;
      const badge=interactive&&can?circle(p,28,'fill="#ffffffc9" stroke="#215675" stroke-width="2"'):'';
      h+=group('n'+i,hint(t,i,tips),shape+badge+(mini?'':label(p,t.labels[i])),can,interactive);
    });
    return h;
  }
  function svg(html){return '<svg class="drawing" aria-hidden="true" viewBox="-35 -35 670 670">'+html+'</svg>';}
  function render(el,hintEl,s,simple,edit){
    const {t,tips,open}=s;
    const old=el.contains(document.activeElement)&&document.activeElement.dataset.key;
    const basic=!available(t,tips)?'Select a circled letter to change the tip pattern.':simple?'Select a circled letter or a solid line to edit.':
        el.id!=='graph'?'Select a circled letter or contact to edit.':'Select a circled letter to change a tip. Select a dot or orange edge to change a contact.';
    el.setAttribute('aria-label',simple?'Contact graph for template '+t.number:'Full planar map of template '+t.number);
    el.classList.toggle('simple',simple);
    el.innerHTML=(simple?graph:anatomy)(t,tips,open,true);
    hintEl.textContent=basic;
    for(const g of el.querySelectorAll('[data-key]')){
      g.onmouseenter=g.onfocus=()=>{hintEl.textContent=g.dataset.hint;};
      g.onmouseleave=g.onblur=()=>{hintEl.textContent=basic;};
      if(!g.hasAttribute('role'))continue;
      const key=g.dataset.key, id=+key.slice(1);
      g.onclick=()=>key[0]==='e'?edit(null,id):edit(key[0]==='f'?t.nodes.indexOf(id):id,null);
      g.onkeydown=e=>{if(e.key===' '||e.key==='Enter'){e.preventDefault();g.onclick();}};
      if(key===old)g.focus({preventScroll:true});
    }
  }
  return {colors,category,description,render,anatomy,graph,svg};
})();
