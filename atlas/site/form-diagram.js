// Draw a completed angle-labelled map or its editable pentagon graph.
const FormDiagram=(()=>{
  'use strict';
  const {$,num,plur}=AtlasUI;
  const {templates,available}=Wheels;
  const round=n=>Math.round(n*100)/100;
  const point=([x,y],[u,v],n)=>{
    const k=n/(Math.hypot(u-x,v-y)||1);
    return [round(x+(u-x)*k),round(y+(v-y)*k)];
  };
  const mean=ps=>[0,1].map(i=>round(ps.reduce((s,p)=>s+p[i],0)/ps.length));
  const line=([x,y],[u,v],attr)=>'<line x1="'+x+'" y1="'+y+'" x2="'+u+'" y2="'+v+'" '+attr+'/>';
  const circle=([x,y],r,attr)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" '+attr+'/>';
  const letter=([x,y],text)=>'<text x="'+x+'" y="'+y+'">'+text+'</text>';
  const canTip=(t,i)=>i>=0&&!!((t.allowed&~t.required)>>i&1);
  const box='0 0 580 300',formBox='-35 -35 670 670';
  function item(key,desc,html,active,interactive){
    if(!interactive)return html;
    return '<g data-key="'+key+'" data-hint="'+desc+'"'+(active?' role="button" tabindex="0" aria-label="'+desc+'"':'')+'>'+html+'</g>';
  }
  function tipHint(t,tips,i){
    const ch=t.labels[i];
    if(t.required>>i&1)return 'Tip '+ch+' is required on form '+t.number+'.';
    if(!canTip(t,i))return ch+' stays a pentagon on this form.';
    return (tips>>i&1?'Bring back pentagon ':'Restore tip ')+ch;
  }
  function tipLabel(p,x,on,r){
    return circle(p,r,'fill="#fffffff0" stroke="'+(on?'#a73047':'#195967')+'" stroke-width="2.4"')+letter(p,x);
  }

  function padlock([x,y],on,scale=1){
    return '<g transform="translate('+x+' '+y+') scale('+scale+')" pointer-events="none">'+
      circle([0,0],20,'fill="white" stroke="'+(on?'#b55a09':'#38556b')+'" stroke-width="3"')+
      '<path d="M-6 0v-5a6 6 0 0 1 12 0v5" fill="none" stroke="#304f66" stroke-width="3.5"/>'+
      '<rect x="-10" y="-2" width="20" height="13" rx="3" fill="#304f66"/></g>';
  }
  function create({shapes,colors,category,graph,leadText,locks,graphBox=box,glyph}){
    const shapeName=t=>shapes[t.shape];
    const forms=t=>templates.filter(q=>q.shape===t.shape&&q.size);
    const svg=h=>'<svg class="drawing simple" aria-hidden="true" viewBox="'+graphBox+'">'+h+'</svg>';
    function anatomy(t,tips=0,open=0,interactive=false){
      const xy=t.xy.map(p=>p.map(v=>round(v*600)));
      const rings=t.faces.map(([v])=>v.map(i=>xy[i]));
      const centers=t.nodes.map(i=>mean(rings[i]));
      const slots=available(t,tips),fixed=interactive&&locks?locks(t,tips):0;
      let h='',letters='',marks='';
      for(const f of [t.outer,...t.faces.map((_,i)=>i).filter(i=>i!==t.outer)]){
        const i=t.nodes.indexOf(f),word=t.faces[f][1],ring=rings[f],c=mean(ring),outer=f===t.outer;
        const tip=i>=0&&(tips>>i&1),can=canTip(t,i);
        const fill=tip?colors.Tip:colors[category(word,i,t,f)];
        const ps=outer?ring.map(q=>point(q,c,-27)):ring;
        let face='<polygon points="'+ps.join(' ')+'" class="facet'+(outer?' outside':'')+'" fill="'+fill+'"/>';
        if(word.includes(3)&&word.includes(6)){
          word.forEach((k,j)=>{
            if(k!==3)return;
            const p=ring[j],v=t.faces[f][0][j];
            const offset=locks?Math.max(t.points.includes(v)?21:13,.27*Math.hypot(p[0]-c[0],p[1]-c[1])):13;
            face+=circle(point(p,c,outer?-13:offset),4.2,'fill="#4a6272"');
          });
        }
        const hint=i>=0?tipHint(t,tips,i):(outer?'Outer face ':'Form face ')+f+' · '+
          (word.every(k=>k===word[0])?word.length+' × '+(180-360/word[0])+'°':word.map(k=>(180-360/k)+'°').join(' '));
        h+=item(i>=0?'n'+i:'f'+f,hint,face,can,interactive);
        if(i>=0)letters+=can?tipLabel(c,t.labels[i],tip,interactive?23:28):letter(c,t.labels[i]);
      }
      t.points.forEach((v,e)=>{
        if(!(slots>>e&1))return;
        const pos=xy[v],on=open>>e&1;
        const ends=t.edges[e].map(i=>point(pos,centers[i],19));
        const locked=fixed>>e&1;
        const mark=locked?padlock(pos,on,.83):on?line(...ends,'stroke="#834315" stroke-width="17"')+line(...ends,'stroke="#ff9a33" stroke-width="10"'):
          circle(pos,interactive?11:10,'fill="white" stroke="#264961" stroke-width="4"');
        marks+=item('e'+e,locked?t.names[e]+' must stay '+(on?'open':'closed')+'.':(on?'Close ':'Open ')+t.names[e],mark+circle(pos,26,'fill="transparent"'),true,interactive);
      });
      return h+'<g pointer-events="none">'+letters+'</g>'+marks;
    }
    function card(t){
      return '<svg class="drawing" aria-hidden="true" viewBox="'+formBox+'">'+anatomy(t,t.required)+'</svg>';
    }
    function render(el,hint,s,simple,edit){
      const {t,tips,open}=s;
      const old=el.contains(document.activeElement)&&document.activeElement.dataset.key;
      const lead=leadText?leadText(s,simple):t.full_only?'All tips are required on this form.':!available(t,tips)?'Select a coral tip to bring back its pentagon.':
        simple?'Select a ringed letter or a solid line to edit.':'Select a ringed letter, a white dot or an orange edge to edit.';
      el.setAttribute('viewBox',simple?graphBox:formBox);
      el.setAttribute('aria-label',(simple?'Contacts for form ':'Completed map of form ')+t.number);
      el.classList.toggle('simple',simple);
      el.innerHTML=(simple?graph:anatomy)(t,tips,open,true);
      hint.textContent=lead;
      for(const g of el.querySelectorAll('[data-key]')){
        g.onmouseenter=g.onfocus=()=>{hint.textContent=g.dataset.hint;};
        g.onmouseleave=g.onblur=()=>{hint.textContent=lead;};
        if(!g.hasAttribute('role'))continue;
        const k=g.dataset.key,i=Number(k.slice(1));
        g.onclick=()=>k[0]==='e'?edit(null,i):edit(i,null);
        g.onkeydown=e=>{if(e.key===' '||e.key==='Enter'){e.preventDefault();g.onclick();}};
        if(k===old)g.focus({preventScroll:true});
      }
    }
    function setup(choose){
      for(const [key,label] of Object.entries(shapes)){
        const list=templates.filter(t=>t.shape===+key&&t.size);
        if(!list.length)continue;
        const total=list.reduce((a,t)=>a+t.size,0),k=list.reduce((a,t)=>a+t.cores.length,0);
        const b=document.createElement('button');
        b.className='columns';
        b.id='shape'+key;
        b.setAttribute('aria-label',[label,plur(list.length,'form'),plur(k,'core'),plur(num(total),'type')].join(', '));
        b.innerHTML='<span>'+(glyph?glyph(list[0]):svg(graph(list[0],0,0,false,null,true)))+label+'</span>'+
          '<span>'+list.length+'</span><span>'+k+'</span><strong>'+num(total)+'</strong>';
        b.onclick=()=>choose(list[0]);
        $('shapes').append(b);
      }
    }
    function summary(t){
      for(const key of Object.keys(shapes))$('shape'+key)?.setAttribute('aria-pressed',+key===t.shape);
    }
    return {anatomy,graph,svg,render,card,setup,summary,forms,shapeName};
  }
  return {create,line,circle,letter,canTip,item,tipHint,tipLabel,padlock,mean};
})();
