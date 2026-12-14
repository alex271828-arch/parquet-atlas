// Same pentagon labels and contact order in the two disks, the two graphs,
// the pattern galleries, and the angle-labelled 3D meshes.
const DiamondMap=(()=>{
  'use strict';
  const {$,num,modal,plur}=AtlasUI;
  const {templates,available,bits,count}=Wheels;
  const colors={'A–D':'#77bdef','a–d':'#59c8b4',Join:'#f5cc7a',Belt:'#f5cc7a',
    'Mixed angles':'#c3d7eb',Triangle:'#edf5fc',Rectangle:'#b1a7dc',Hexagon:'#deeef3',Tip:'#f28d99'};
  const pIndex=[4,5,6,7,18,19,20,21];
  const category=(w,i,t,f)=>i!=null&&i>=0?(i<4?'A–D':'a–d'):
    t.faceOrder[f]>=28?(t.word==='R'?'Belt':'Join'):w.some(k=>k!==w[0])?'Mixed angles':
    ({3:'Triangle',4:'Rectangle',6:'Hexagon'})[w[0]];
  const origins=t=>['Upper disk','Lower disk',t.word==='R'?'Belt':'Join'];
  function origin(t,f){
    const i=t.faceOrder[f.templateFace];
    const side=origins(t)[i>=28?2:i>=14?1:0];
    return (f.node==null?side:'Pentagon '+t.labels[f.node])+' · Template face '+f.templateFace;
  }

  const positions=[[43,123],[150,207],[257,123],[150,39],[353,123],[460,207],[567,123],[460,39]];
  const graphBox='0 0 610 246',plateBox='-14 -14 628 628';
  const line=([x,y],[u,v],style)=>'<line x1="'+x+'" y1="'+y+'" x2="'+u+'" y2="'+v+'" '+style+'/>';
  const circle=([x,y],r,style)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" '+style+'/>';
  const label=([x,y],v)=>'<text x="'+x+'" y="'+y+'">'+v+'</text>';
  const toward=([x,y],[a,b],size)=>{
    const k=size/(Math.hypot(a-x,b-y)||1);
    return [x+k*(a-x),y+k*(b-y)];
  };
  function group(key,desc,html,active,interactive){
    if(!interactive)return html;
    return '<g data-key="'+key+'" data-hint="'+desc+'"'+(active?' role="button" tabindex="0" aria-label="'+desc+'"':'')+'>'+html+'</g>';
  }
  function tipTitle(t,tips,i){
    const p=t.labels[i];
    return !(t.allowed>>i&1)?'Pentagon '+p+' is fixed for this join.':(tips>>i&1?'Bring back pentagon ':'Restore tip ')+p;
  }
  function graph(t,tips=0,open=0,interactive=false,test=null){
    const slots=available(t,tips);
    let h='';
    t.edges.forEach(([i,j],e)=>{
      const a=positions[i],b=positions[j],on=open>>e&1,off=!(slots>>e&1),name=t.names[e];
      const mark=test?(test[0]>>e&1?1:test[1]>>e&1?2:0):0;
      const color=off?'#becdd9':test?(mark===1?'#006f70':mark===2?'#9d4b16':'#bbcbd7'):on?'#ed8123':'#51738d';
      const style='stroke="'+color+'" stroke-width="'+(off?4:mark?11:on?14:7)+'"'+(off?' stroke-dasharray="7 12"':mark===2?' stroke-dasharray="13 11"':'');
      const hit=interactive?line(a,b,'stroke="transparent" stroke-width="44"'):'';
      h+=group('e'+e,off?name+' is unavailable beside a tip.':(on?'Close ':'Open ')+name,line(a,b,style)+hit,!off,interactive);
    });
    positions.forEach((p,i)=>{
      const tip=tips>>i&1,can=t.allowed>>i&1;
      const fill=tip?colors.Tip:colors[i<4?'A–D':'a–d'];
      const badge=interactive&&can?circle(p,24,'fill="#ffffffe8" stroke="'+(tip?'#a83142':'#264961')+'" stroke-width="2.1"'):'';
      const node=circle(p,interactive?32:35,'fill="'+fill+'" stroke="'+(tip?'#923a50':'#274b65')+'" stroke-width="3"');
      h+=group('n'+i,tipTitle(t,tips,i),node+badge+label(p,t.labels[i]),can,interactive);
    });
    return h;
  }
  function anatomy(t,tips=0,open=0,interactive=false){
    const layout=DiamondLayout[t.word],slots=available(t,tips);
    let h='',letters='',marks='';
    layout.faces.forEach((ps,j)=>{
      const i=pIndex.indexOf(j),f=t.faceOrder.indexOf(j),w=layout.angles[j];
      const tip=i>=0&&(tips>>i&1),kind=category(w,i,t,f);
      const fill=tip?colors.Tip:colors[kind];
      const center=[0,1].map(k=>ps.reduce((v,p)=>v+p[k],0)/ps.length);
      let shape='<polygon points="'+ps.join(' ')+'" class="facet" fill="'+fill+'"/>';
      if(w.some(k=>k!==w[0])){
        w.forEach((k,l)=>{
          if(k===3)shape+=circle(toward(ps[l],center,13),3.6,'fill="#455c75" stroke="none"');
        });
      }
      const tipHint=i>=0?tipTitle(t,tips,i):'Template face '+f+' · '+w.map(k=>180-360/k+'°').join(' ');
      h+=group(i<0?'f'+j:'n'+i,tipHint,shape,i>=0&&(t.allowed>>i&1),interactive);
      if(i>=0){
        const pos=layout.labels[i];
        if(interactive&&(t.allowed>>i&1))letters+=circle(pos,22,'fill="#ffffffdc" stroke="'+(tip?'#9b3442':'#27526e')+'" stroke-width="2.4"');
        letters+=label(pos,t.labels[i]);
      }
    });
    layout.contacts.forEach((p,e)=>{
      if(!(slots>>e&1))return;
      const [a,b]=t.edges[e].map(i=>toward(p,layout.labels[i],17));
      const on=open>>e&1;
      const mark=on?line(a,b,'stroke="#794019" stroke-width="15"')+line(a,b,'stroke="#ff9429" stroke-width="9"'):
        circle(p,11,'fill="white" stroke="#244d69" stroke-width="4"');
      marks+=group('e'+e,(on?'Close ':'Open ')+t.names[e],mark+circle(p,22,'fill="transparent"'),true,interactive);
    });
    return h+'<g pointer-events="none">'+letters+'</g>'+marks;
  }
  const svg=html=>'<svg class="drawing simple" aria-hidden="true" viewBox="'+graphBox+'">'+html+'</svg>';
  function render(el,hint,s,simple,edit){
    const {t,tips,open}=s;
    const old=el.contains(document.activeElement)&&document.activeElement.dataset.key;
    const message=!available(t,tips)?'Select a ringed letter to change a tip.':simple?
      'Select a ringed letter or a solid line to edit.':'The outer rims meet when folded. Select a circled letter or a contact to edit.';
    el.setAttribute('viewBox',simple?graphBox:plateBox);
    el.setAttribute('aria-label',(simple?'Contacts':'Template')+' for join '+t.word);
    el.classList.toggle('simple',simple);
    el.innerHTML=(simple?graph:anatomy)(t,tips,open,true);
    hint.textContent=message;
    for(const g of el.querySelectorAll('[data-key]')){
      g.onmouseenter=g.onfocus=()=>{hint.textContent=g.dataset.hint;};
      g.onmouseleave=g.onblur=()=>{hint.textContent=message;};
      if(!g.hasAttribute('role'))continue;
      const key=g.dataset.key,i=Number(key.slice(1));
      g.onclick=()=>key[0]==='e'?edit(null,i):edit(i,null);
      g.onkeydown=e=>{if(e.key===' '||e.key==='Enter'){e.preventDefault();g.onclick();}};
      if(key===old)g.focus({preventScroll:true});
    }
  }

  const code=w=>w==='R'?'<span class="beltCode">R · Belt</span>':'<span class="strip">'+
    [...w].map(s=>'<b class="'+({'+':'up','-':'low','0':'zero'})[s]+'">'+(s==='-'?'−':s)+'</b>').join('')+'</span>';
  const short=t=>[...t.word].flatMap((ch,i)=>ch==='+'?['ABC'[i]]:ch==='-'?['abc'[i]]:[]);
  const description=t=>t.word==='R'?'Belt of eight rectangles':t.word==='000'?'Three shared edges':
    'Short '+(short(t).length>1?'bases':'base')+' on '+short(t).join(', ');
  const joinTitle=t=>t.word+' · '+description(t);
  function seam(w){
    const belt=w==='R';
    let out='<svg viewBox="0 0 156 56" class="seam" aria-hidden="true">';
    if(belt){
      for(let i=0;i<8;i++)out+='<rect x="'+(2+i*19)+'" y="10" width="19" height="36" fill="#ffe0a2" stroke="#935817" stroke-width="1.7"/>';
      out+=line([2,10],[154,10],'stroke="#2977ad" stroke-width="4"')+line([2,46],[154,46],'stroke="#087863" stroke-width="4"');
    }else [...w].forEach((s,i)=>{
      const x=i*52+26, lo=s==='+'?11:21,hi=s==='-'?11:21;
      out+='<g transform="translate('+x+' 28)">';
      out+=label([0,-19],'ABC'[i])+label([0,18],'abc'[i]);
      if(s==='0')out+=line([-20,0],[20,0],'stroke="#536d82" stroke-width="3"');
      else out+='<polygon points="'+[[-lo,-8],[lo,-8],[hi,8],[-hi,8]].join(' ')+'" fill="#ffdf9c" stroke="#876039" stroke-width="1.7"/>'+
        line([-lo,-8],[lo,-8],'stroke="#2778b0" stroke-width="3"')+line([-hi,8],[hi,8],'stroke="#047763" stroke-width="3"');
      out+='</g>';
    });
    return out+'</svg>';
  }
  function setup(choose){
    for(const t of templates){
      const b=document.createElement('button');
      b.id='join'+t.number;
      const size=num(t.size)+(t.size===1?' type':' types');
      b.setAttribute('aria-label','Join '+t.word+', '+size);
      b.title=joinTitle(t)+' · '+plur(t.cores.length,'core')+' · '+size;
      b.innerHTML=code(t.word)+'<span class="joinCount">'+num(t.size)+'</span>';
      b.disabled=!t.size;
      if(t.size)b.onclick=()=>choose(t);
      $('joins').append(b);
    }
    const key=document.createElement('button');
    key.id='joinKey';key.innerHTML='<b>?</b>Join key';
    key.setAttribute('aria-haspopup','dialog');
    key.onclick=joinKey;
    $('joins').append(key);
    $('joinSummary').onclick=joinKey;
  }
  function summary(t){
    for(const q of templates)$('join'+q.number).setAttribute('aria-pressed',q===t);
    $('joinSummary').innerHTML=seam(t.word)+'<span>'+description(t)+'<small>Template '+t.number+' · '+plur(t.cores.length,'core')+'</small></span>';
  }
  function joinKey(){
    modal('Reading the joins','<p>The three positions are A/a, B/b and C/c. Each number counts the types of that join that meet your current face conditions. The diagrams show how the disks meet.</p>'+
      [['000','Direct join','At 0 the two pentagons share an edge.'],['0+0','Plus','The trapezoid has its short base on the uppercase pentagon, here B.'],
       ['+0-','Minus','A minus puts the short base on the lowercase pentagon. Here A and c have short bases.'],
       ['R','Belt','Eight rectangles separate the two disks along the entire rim.']].map(([w,label,desc])=>
         '<div class="joinExample"><div>'+seam(w)+code(w)+'</div><p><strong>'+label+'</strong><br>'+desc+'</p></div>').join('')+
      '<p>Reversing the three positions or exchanging the two disks gives the same join. The 27 words reduce to ten distinct joins. The belt is the eleventh.</p>'+
      '<p><a href="two-diamonds.pdf" target="_blank" rel="noopener">Illustrated construction and counts (PDF)</a></p>');
  }
  function explain(s,limits,slots){
    const {t,tips,open,c}=s;
    const pair=limits.pairs[0],required=limits.positive[0];
    const coupled=pair&&pair.every(m=>count(m)===1);
    const test=pair||(required?[required,0]:null);
    const names=m=>bits(t.names,m).join(', ')||'None';
    const availableNames=slots&~((test?.[0]||0)|(test?.[1]||0));
    const row=(key,text,cls='')=>'<dt class="'+cls+'">'+key+'</dt><dd>'+text+'</dd>';
    const note=!slots?'Every contact meets a restored tip. This core gives one type.':
      coupled?names(pair[0])+' and '+names(pair[1])+' must open or close together.':
      pair?'Open at least one contact in each group, or leave both groups closed.':
      required?'At least one of the highlighted contacts must be open.':
      'Any subset of the remaining contacts can open, including the empty set.';
    modal('Opening rules · Core '+c.number,'<p>'+note+'</p><div class="rulePicture">'+svg(graph(t,tips,open,false,test))+'</div>'+
      '<dl class="ruleInfo">'+(test?row(pair?'Solid teal':'Required group',names(test[0]),'teal'):'')+
      (pair?row('Dashed brown',names(pair[1]),'brown'):'')+(availableNames?row('Free contacts',names(availableNames)):'')+row('Open now',names(open))+'</dl>'+
      (coupled?'<p>When open, these two edges have equal lengths.</p>':
        pair?'<p>Closing the face boundaries requires equal total opening lengths in the two groups. Their numbers of open contacts can differ.</p>':'')+
      '<p>This tip pattern gives <strong>'+plur(c.matchCount??c.masks.length,c.matchCount==null?'type':'matching type')+'</strong> after symmetry reduction.</p>');
  }
  return {render,svg,anatomy,graph,category,colors,setup,origin,summary,joinTitle,explain};
})();
