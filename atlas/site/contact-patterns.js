// Contact graphs whose constraints are single-site locks and groups
// of equal opening lengths. A group may be forced to stay open.
const ContactPatterns=(()=>{
  'use strict';
  const {plur,modal}=AtlasUI;
  const {bits,available,rules}=Wheels;
  const {line,circle,letter,canTip,item,tipHint,tipLabel,padlock,mean}=FormDiagram;
  const closed=limits=>limits.pairs.reduce((m,[a,b])=>a&&b?m:m|a|b,0);
  const required=limits=>limits.positive.reduce((a,b)=>a|b,0);
  const at=(t,tips)=>rules({t,tips,c:t.placements.get(tips).c});
  const locks=(t,tips)=>{
    const limits=at(t,tips);
    return closed(limits)|required(limits);
  };
  // Merge pair equations such as AB = BC and BC = AC into one control.
  function groups(limits){
    let result=[];
    for(const [a,b] of limits.pairs){
      if(!a||!b)continue;
      let m=a|b;
      result=result.filter(g=>{if(!(g&m))return true;m|=g;return false;});
      result.push(m);
    }
    return result;
  }
  function restrictions(t,limits){
    const out=[],names=m=>bits(t.names,m).join(', ');
    if(closed(limits))out.push(['Fixed closed',names(closed(limits))]);
    if(required(limits))out.push(['Fixed open',names(required(limits))]);
    for(const m of groups(limits))out.push([m&required(limits)?'Equal lengths':'Open together',names(m)]);
    return out;
  }
  function condition(t,limits){
    const [first]=restrictions(t,limits);
    if(!first)return '';
    const [label,names]=first;
    const list=names.replace(/, ([^,]+)$/, ' and $1');
    if(label==='Open together')return list+' open and close together.';
    return list+' must stay '+(label==='Fixed open'?'open.':'closed.');
  }
  function tick(a,b,on){
    const angle=Math.atan2(b[1]-a[1],b[0]-a[0])*180/Math.PI;
    const color=on?'#984906':'#244e68';
    return '<g transform="translate('+mean([a,b]).join(' ')+') rotate('+angle+')" pointer-events="none">'+
      '<path d="M-6 -14v28 M6 -14v28" stroke="white" stroke-width="10"/>'+
      '<path d="M-6 -14v28 M6 -14v28" stroke="'+color+'" stroke-width="5"/></g>';
  }
  function create({shapes,component,glyphs,positions,graphBox,primary,extension,front,showLinks=false,centerColor}){
    const colors={[primary]:'#60cbb4',[extension]:'#f5cc7a',...(centerColor?{'Central face':centerColor}:{}),'Other pentagons':'#82bff1',
      'Mixed angles':'#c1d5e9',Triangle:'#f0f7ff',Rectangle:'#b6abe2',Hexagon:'#9ed7e6',Decagon:'#94aee0',Tip:'#f28d99'};
    const category=(w,i,t,f)=>centerColor&&f===t.center?'Central face':i!=null&&i>=0?component(t,i):w.some(k=>k!==w[0])?'Mixed angles':
      ({3:'Triangle',4:'Rectangle',5:'Other pentagons',6:'Hexagon',10:'Decagon'})[w[0]];
    const origin=(t,f)=>(f.templateFace===t.center?'Central face · ':f.node!=null?'Pentagon '+t.labels[f.node]+' · ':'')+'Form face '+f.templateFace;
    // Aim the initial view at as many of the lettered pentagons as possible.
    // Each restored tip replaces its face normal by the radial direction.
    function direction({vertices,faces,tips}){
      const normals=[];
      for(const f of faces)if(f.node!=null)normals[f.node]=f.normal;
      for(const {v,node} of tips)normals[node]=vertices[v].map(x=>x/Math.hypot(...vertices[v]));
      // Leave room for a side extension once the main triangle is visible.
      const sweep=front===3?9:5,cap=front===3 ? .50 : .70;
      let best=-Infinity,eye;
      for(let i=-sweep;i<=sweep;i++)for(let j=-10;j<=10;j++){
        const a=i*.105+.035,b=j*.135+.04;
        const d=[Math.sin(a),-Math.cos(a)*Math.cos(b),Math.cos(a)*Math.sin(b)];
        let score=-.06*(a*a+b*b);
        for(const [k,[x,y,z]] of normals.entries()){
          const depth=x*d[0]+y*d[1]+z*d[2];
          score+=(k<front?1.35:1)*Math.min(cap,Math.max(0,depth));
          if(k<front&&depth<.28)score-=.8;
        }
        if(score>best){best=score;eye=d;}
      }
      return eye;
    }
    function glyph(t){
      const coords=glyphs[t.shape];
      return '<svg viewBox="0 0 72 28" aria-hidden="true">'+
        t.edges.map(([i,j])=>line(coords[i],coords[j],'stroke="#395b71" stroke-width="3"')).join('')+
        coords.map((p,i)=>circle(p,4.25,'fill="'+colors[component(t,i)]+'" stroke="#224d64" stroke-width="1.7"')).join('')+'</svg>';
    }
    function graph(t,tips=0,open=null,interactive=false){
      const ps=positions(t),limits=at(t,tips);
      const slots=available(t,tips),fixed=locks(t,tips);
      if(open==null)open=required(limits);
      const linked=showLinks?groups(limits).reduce((m,g)=>m|g,0):0;
      let h='';
      t.edges.forEach(([i,j],e)=>{
        const a=ps[i],b=ps[j],on=open>>e&1,off=!(slots>>e&1),lock=fixed>>e&1,name=t.names[e];
        const style=off?'stroke="#b2c4d1" stroke-width="5" stroke-dasharray="9 14"':
          on?'stroke="#f28a23" stroke-width="15"':'stroke="#50738e" stroke-width="9"';
        const hint=off?name+' touches a restored tip.':lock?name+' must stay '+(on?'open':'closed')+'.':(on?'Close ':'Open ')+name;
        const hit=interactive?line(a,b,'stroke="transparent" stroke-width="58"'):'';
        const symbol=lock?padlock(mean([a,b]),on):linked>>e&1?tick(a,b,on):'';
        h+=item('e'+e,hint,line(a,b,style)+symbol+hit,!off,interactive);
      });
      [...t.labels].forEach((ch,i)=>{
        const p=ps[i],tip=tips>>i&1,can=canTip(t,i);
        const fill=tip?colors.Tip:colors[component(t,i)];
        const node=circle(p,39,'fill="'+fill+'" stroke="'+(tip?'#93324d':'#214961')+'" stroke-width="3.6"');
        const badge=interactive&&can?tipLabel(p,ch,tip,28):letter(p,ch);
        h+=item('n'+i,tipHint(t,tips,i),node+badge,can,interactive);
      });
      return h;
    }
    function leadText(s,simple){
      const {t,tips}=s,slots=available(t,tips),limits=rules(s);
      if(t.full_only)return 'This form requires every tip. No contacts remain.';
      if(!slots)return 'Select a ringed tip to bring back its pentagon.';
      const note=condition(t,limits);
      if(note)return note;
      const target=simple?'a solid line':'a white dot or orange edge';
      return 'Select '+(t.allowed?'a ringed letter or ':'')+target+' to edit.';
    }
    const diagrams=FormDiagram.create({shapes,colors,category,graph,leadText,locks,glyph,graphBox});
    const {svg}=diagrams;
    function tipSummary(t){
      if(!t.allowed)return 'Every pentagon stays in place on this form.';
      const sets=t.maximal.map(set=>'{'+[...set].join(', ')+'}');
      if(t.full_only)return 'All tips in '+sets[0]+' are required.';
      if(sets.length===1&&t.maximal[0].length===1)return 'You can restore '+t.maximal[0]+' or leave it as a pentagon.';
      return 'Choose any subset of '+(sets.length===1?sets[0]:sets.slice(0,-1).join(', ')+' or '+sets.at(-1))+', including the empty set.';
    }
    function tipRules(s){
      const {t,tips}=s;
      modal('Tip rules · Form '+t.number,'<p><strong>'+tipSummary(t)+'</strong></p>'+
        '<div class="rulePicture">'+svg(graph(t,tips,s.open))+'</div><p>Restored now · <strong>'+(bits([...t.labels],tips).join(', ')||'None')+'</strong></p>'+
        '<p>Restoring a tip shrinks its pentagon to a point where five 60° corners meet. Dashed lines mark contacts lost in the process.</p>'+
        (t.labels.includes('U')?'<p>U is an isolated pentagon. Restoring it leaves all contacts intact.</p>':'')+
        '<p>This form gives <strong>'+plur(t.cores.length,t.geometryCount==null?'distinct core':'matching core')+'</strong> after accounting for symmetries of the whole form, including reflections.</p>');
    }
    function explain(s,limits,slots){
      const {t,tips,c,open}=s;
      const names=m=>bits(t.names,m).join(', ')||'None';
      const free=slots&~(required(limits)|closed(limits)|limits.pairs.reduce((m,[a,b])=>m|a|b,0));
      const row=(a,b)=>'<dt>'+a+'</dt><dd>'+b+'</dd>';
      const linked=groups(limits);
      const note=!slots?'Every contact touches a restored tip. No contact remains to open.':
        condition(t,limits)||'You can open any subset of the remaining contacts, including the empty set.';
      const why=[];
      if(linked.length){
        const group=linked[0],letters=bits(t.names,group);
        why.push('For the faces to close, the opening lengths must satisfy <strong>'+
          letters.map(x=>'ℓ('+x+')').join(' = ')+'</strong>.'+
          (required(limits)&group?'':' A closed contact has length zero.'));
      }
      if(required(limits))why.push('Closing a required opening would force a side of a face to have zero or negative length.');
      if(closed(limits))why.push('The face closure equations force both of these openings to have zero length.');
      modal('Opening rules · Core '+c.number,'<p><strong>'+note+'</strong></p>'+
        '<div class="rulePicture">'+svg(graph(t,tips,open))+'</div><dl class="ruleInfo">'+
        restrictions(t,limits).map(r=>row(...r)).join('')+
        (free?row('Free contacts',names(free)):'')+row('Open now',names(open))+'</dl>'+
        why.map(p=>'<p>'+p+'</p>').join('')+'<p>This tip pattern gives <strong>'+plur(c.matchCount??c.masks.length,c.matchCount==null?'distinct type':'matching type')+'</strong> up to symmetry.</p>');
    }
    return {colors,category,...diagrams,origin,direction,tipSummary,tipRules,explain,restrictions,condition,closed};
  }
  return {create};
})();
