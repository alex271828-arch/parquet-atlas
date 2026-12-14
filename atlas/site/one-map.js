// One diamond. Use the register's ABCD orientation in every diagram and model.
const OneMap=(()=>{
  'use strict';
  const {plur,modal}=AtlasUI;
  const {bits,available,count}=Wheels;
  const shapes={4:'Diamond alone',5:'Separate edge',6:'Two leaves',7:'One leaf'};
  const colors={'A–D':'#60cbb4','Other pentagons':'#82bff1','Along D':'#f5cc7a','Mixed angles':'#c1d5e9',
    Triangle:'#f0f7ff',Rectangle:'#b6abe2',Hexagon:'#9ed7e6',Decagon:'#94aee0',Tip:'#f28d99'};
  const category=(w,i,t,f)=>i!=null&&i>=0&&i<4?'A–D':f>=6&&f<9?'Along D':
    w.some(k=>k!==w[0])?'Mixed angles':({3:'Triangle',4:'Rectangle',5:'Other pentagons',6:'Hexagon',10:'Decagon'})[w[0]];
  const origin=(t,f)=>(f.node!=null?'Pentagon '+t.labels[f.node]:f.templateFace<9?'Diamond patch':'Complement')+
    ' · Form face '+f.templateFace;
  const {line,circle,letter,canTip,item,tipHint,tipLabel}=FormDiagram;
  function positions(t){
    const extra=t.shape===5||t.labels.includes('U');
    const cx=extra?223:t.shape===7?354:290, dx=t.shape===6?131:146;
    const ps=[[cx-dx,150],[cx,258],[cx+dx,150],[cx,42]];
    if(extra)ps.push([508,t.labels.length===6?64:150],[508,236]);
    else ps.push([43,150],[537,150]);
    return ps;
  }
  function graph(t,tips=0,open=0,interactive=false,test=null,glyph=false){
    const ps=positions(t),slots=available(t,tips);
    let h='';
    t.edges.forEach(([i,j],e)=>{
      const a=ps[i],b=ps[j],on=open>>e&1,off=!(slots>>e&1),name=t.names[e];
      const mark=test?(test[0]>>e&1?1:test[1]>>e&1?2:0):0;
      const color=glyph?(i>=4||j>=4?'#c55b17':'#365e77'):off?'#bfccd7':
        test?(mark===1?'#00706a':mark===2?'#a74e0e':'#afc1cf'):on?'#ef8523':'#50738e';
      const attr='stroke="'+color+'" stroke-width="'+(glyph?20:off?4:mark?13:on?15:8)+'"'+
        (off?' stroke-dasharray="8 13"':mark===2?' stroke-dasharray="16 15"':'');
      const hit=interactive?line(a,b,'stroke="transparent" stroke-width="54"'):'';
      h+=item('e'+e,off?name+' touches a restored tip.':(on?'Close ':'Open ')+name,
        line(a,b,attr)+hit,!off,interactive);
    });
    [...t.labels].forEach((ch,i)=>{
      const p=ps[i],tip=tips>>i&1,can=canTip(t,i);
      const fill=tip?colors.Tip:i<4?colors['A–D']:colors['Other pentagons'];
      const node=circle(p,36,'fill="'+fill+'" stroke="'+(tip?'#93324d':'#214961')+'" stroke-width="'+(glyph?11:3.6)+'"');
      const badge=glyph?'':(interactive&&can?tipLabel(p,ch,tip,26):letter(p,ch));
      h+=item('n'+i,tipHint(t,tips,i),node+badge,can,interactive);
    });
    return h;
  }
  const diagrams=FormDiagram.create({shapes,colors,category,graph});
  const {svg}=diagrams;
  function tipSummary(t){
    const sets=t.maximal.map(set=>'{'+[...set].join(', ')+'}');
    if(t.full_only)return 'The entire set '+sets[0]+' is required.';
    if(sets.length===1&&t.maximal[0].length===1)return 'You can restore '+t.maximal[0]+' or leave it as a pentagon.';
    return 'Choose any subset of '+(sets.length===1?sets[0]:sets.slice(0,-1).join(', ')+' or '+sets.at(-1))+', including the empty set.';
  }
  function tipRules(s){
    const {t,tips}=s,extra=t.labels.includes('V')?'U and V are isolated pentagons. Restoring either has no effect on contacts.':
      t.labels.includes('U')?'U is an isolated pentagon. Restoring it has no effect on contacts.':'';
    const fixed=[...t.eligible].filter(ch=>!(t.allowed>>t.labels.indexOf(ch)&1));
    modal('Tip rules · Form '+t.number,'<p><strong>'+tipSummary(t)+'</strong></p>'+
      '<div class="rulePicture">'+svg(graph(t,tips))+'</div><p>Restored now · <strong>'+(bits([...t.labels],tips).join(', ')||'None')+'</strong></p>'+
      '<p>Restoring a tip shrinks its pentagon to a point where five 60° corners meet. Dashed lines mark contacts used up by the restoration.</p>'+
      (extra?'<p>'+extra+'</p>':'')+
      (fixed.length?'<p>'+fixed.join(' and ')+(fixed.length===1?' passes':' pass')+' the local angle test, but no admissible tip pattern on this form includes '+(fixed.length===1?'it':'them')+'.</p>':'')+
      (t.full_only?'<p>This is one of four forms for which the census gives just one tip pattern. All contacts are used up.</p>':
      '<p>After accounting for symmetries of the whole form, including reflections, there are <strong>'+plur(t.cores.length,t.geometryCount==null?'distinct core':'matching core')+'</strong>. Each core has its own opening patterns.</p>'));
  }
  function explain(s,limits,slots){
    const {t,tips,c,open}=s;
    const test=limits.alternating,required=limits.positive[0],pair=limits.pairs[0];
    const together=pair&&pair.every(m=>count(m)===1);
    const names=m=>bits(t.names,m).join(', ')||'None';
    const free=test?slots&~(test[0]|test[1]):slots;
    const row=(a,b,cls='')=>'<dt class="'+cls+'">'+a+'</dt><dd>'+b+'</dd>';
    const note=!slots?'Every contact touches a restored tip. This core has no ordinary openings.':
      required?(count(required)===1?names(required)+' must stay open.':'Open at least one of '+names(required).replace(', ',' and ')+'.')+' All other available contacts are optional.':
      together?names(pair[0])+' and '+names(pair[1])+' must open or close together.':
      pair?'Open at least one contact in each group, or leave both groups closed.':
      'Any subset of the available contacts can open. You can also leave them all closed.';
    const why=required?'For the faces to close, the total length of the teal openings must exceed that of the brown openings. Only the teal group needs an opening.':
      pair?'For the faces to close, the two groups must have equal total opening lengths.'+(together?'':' Their numbers of open contacts may differ.'):'';
    modal('Opening rules · Core '+c.number,'<p><strong>'+note+'</strong></p>'+
      '<div class="rulePicture">'+svg(graph(t,tips,open,false,test))+'</div><dl class="ruleInfo">'+
      (test?row('Solid teal',names(test[0]),'teal')+row('Dashed brown',names(test[1]),'brown'):'')+
      (free?row('Free contacts',names(free)):'')+row('Open now',names(open))+'</dl>'+
      (why?'<p>'+why+'</p>':'')+'<p>This tip pattern gives <strong>'+plur(c.matchCount??c.masks.length,c.matchCount==null?'distinct type':'matching type')+'</strong> after symmetry reduction.</p>');
  }
  return {colors,category,...diagrams,origin,tipSummary,tipRules,explain};
})();
