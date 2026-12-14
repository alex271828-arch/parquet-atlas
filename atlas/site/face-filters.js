// The unbounded class has no ordinal stream. Any active face condition
// closes the alphabet to the exact words offered by the finite census.
const InfiniteFamilies=(()=>{
  const kinds=[
    {id:'prism',name:'Prism'}, {id:'antiprism',name:'Antiprism'},
    {id:'end',name:'End piece'}, {id:'middle',name:'Middle piece'}
  ];
  const equi=new Map();
  FaceIndex.words.forEach((w,i)=>{
    if(w.every(k=>k===w.length))equi.set(w.length,1<<i);
  });
  const z=1<<FaceIndex.labels.indexOf('Z');
  const sizes=[...equi.keys()].sort((a,b)=>a-b);
  function masks(kind,n){
    switch(kind){
      case 'prism':return [equi.get(n),equi.get(4)];
      case 'antiprism':return [equi.get(n),equi.get(3)];
      case 'end':return [equi.get(n),equi.get(2*n),equi.get(3),z];
      case 'middle':return [equi.get(2*n),z];
    }
  }
  function matches(inside,outside){
    // null means every n >= 3. In particular, an unlisted face is allowed.
    if(!(inside|outside))return null;
    const result=[];
    for(const {id} of kinds){
      const candidates=id==='middle'?sizes.filter(k=>k>=6&&k%2===0).map(k=>k/2):sizes;
      for(const n of candidates){
        const parts=masks(id,n);
        if(parts.includes(undefined))continue;
        const mask=parts.reduce((a,b)=>a|b,0);
        if((mask&inside)===inside && !(mask&outside))result.push({kind:id,n});
      }
    }
    return result;
  }
  const hash=(kind,n)=>'#'+kind+'-'+n;
  return {kinds,matches,hash};
})();

// Each face has one bit, in original census order. Only an active filter
// with a partial match needs a family stream. The URL carries both bit sets.
const FaceFilter=(()=>{
  'use strict';
  const {families,words,labels,shapes,names}=FaceIndex;
  const family=Number(document.documentElement.dataset.chapter||0), data=families[family];
  const $=id=>document.getElementById(id);
  const fmt=n=>n.toLocaleString('en-US');
  const value=new URL(location.href).searchParams.get('faces');
  const spec=/^[\da-f]{1,7}\.[\da-f]{1,7}$/i.test(value)?value.split('.').map(x=>parseInt(x,16)):[0,0];
  const [inside,outside]=spec,active=!!(inside|outside);
  const accepts=(m,a=inside,b=outside)=>(m&a)===a && !(m&b);
  const count=(f,a=inside,b=outside)=>families[f].masks.reduce((s,m,i)=>s+(accepts(m,a,b)?families[f].counts[i]:0),0);
  const totals=families.map((d,f)=>d?count(f):0);
  const sum=x=>x.reduce((s,n)=>s+n,0);
  const infinite=InfiniteFamilies.matches(inside,outside);
  const total=sum(totals),overall=total+(infinite?.length??Infinity);
  totals.push(infinite?.length??Infinity);
  const hits=totals[family];
  const url=(href,a=inside,b=outside)=>{
    const u=new URL(href,location.href);
    if(a||b)u.searchParams.set('faces',a.toString(16)+'.'+b.toString(16));
    else u.searchParams.delete('faces');
    return u.href;
  };
  // For links from a beveled model to a parent in another family,
  // check the parent directly without downloading its entire index.
  const faceBits=new Map();
  words.forEach((w,i)=>{
    for(const order of [w,[...w].reverse()]){
      for(let j=0;j<w.length;j++)faceBits.set(order.slice(j).concat(order.slice(0,j)).join(','),1<<i);
    }
  });
  function acceptsMesh(mesh){
    if(!active)return true;
    let mask=0;
    for(const f of mesh.faces){
      const bit=f.angles&&faceBits.get(f.angles.join(','));
      if(!bit)return false;
      mask|=bit;
    }
    return accepts(mask);
  }
  function hash(f,n){
    const cells=families[f].cells;
    if(!cells)return '#type-'+n;
    const [k,start]=cells.findLast(c=>c[1]<=n);
    return k==='bare'?'#bare':'#'+k+'-'+(n-start+1);
  }
  function cell(key){
    const code=String(key).replace(',','-');
    return data.cells.find(c=>c[0]===code);
  }
  function ordinal(h){
    if(!data.cells)return Number(/^#type-(\d+)(?:-|$)/.exec(h)?.[1])||0;
    if(h==='#bare'&&family===1)return data.size;
    const [k,p,v]=h.slice(1).split('-'),c=cell(k+'-'+p);
    return c && +v>0 && +v<=c[2]?c[1]+Number(v)-1:0;
  }
  function absolute(key,n){return !data.cells?n:cell(key)[1]+n-1;}
  // A bitset and prefix count per 32 types keep the original order intact.
  // All public type numbers are one-based. Range offsets are zero-based.
  let bits,prefix,open;
  const pop=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);
    return ((x+(x>>>4)&0xf0f0f0f)*0x1010101)>>>24;};
  async function build(){
    const res=await fetch('face-index-'+family+'.bin?v=1');
    if(!res.ok)throw Error('Face index unavailable ('+res.status+')');
    const seq=new Uint8Array(await new Response(res.body.pipeThrough(new DecompressionStream('gzip'))).arrayBuffer());
    if(seq.length!==data.size)throw Error('Incomplete face index');
    const yes=Uint8Array.from(data.masks,m=>Number(accepts(m)));
    bits=new Uint32Array(Math.ceil(data.size/32));
    prefix=new Uint32Array(bits.length+1);
    for(let i=0,j=0;j<bits.length;j++){
      let m=0;
      for(let k=0;k<32;k++)m|=yes[seq[i++]]<<k;
      bits[j]=m;
      prefix[j+1]=prefix[j]+pop(m);
    }
    if(prefix[bits.length]!==hits)throw Error('Inconsistent face index');
  }
  function ok(n){
    return n>=1 && n<=data.size && (!bits || !!(bits[(n-1)>>>5]&(1<<((n-1)&31))));
  }
  function rank(n){
    if(!bits)return n;
    const i=n>>>5,r=n&31;
    return prefix[i]+(r?pop(bits[i]&((1<<r)-1)):0);
  }
  function nth(k){
    if(!bits)return k;
    let a=0,b=bits.length;
    while(a+1<b){const m=(a+b)>>>1;if(prefix[m]>=k)b=m;else a=m;}
    let x=bits[a];
    for(let j=k-prefix[a]-1;j>0;j--)x&=x-1;
    return 32*a+32-Math.clz32(x&-x);
  }
  function range(start,size,base=0){
    const before=rank(base+start-1),n=rank(base+start+size-1)-before;
    const at=i=>i>=0&&i<n?nth(before+1+i)-base:null;
    return {size:n,at,first:at(0),index:v=>rank(base+v)-before-1};
  }
  function allow(n){
    if(!active||ok(n))return true;
    setTimeout(()=>AtlasUI.announce('This type is excluded by the face filter.'),0);
    return false;
  }
  function go(n){
    if(n && ok(n))open(hash(family,n));
  }
  function pager(){
    if(!active)return;
    const n=ordinal(location.hash),i=rank(n);
    if(!ok(n))throw Error('Excluded viewer address');
    const prev=$('prev'),next=$('next'),random=$('random');
    prev.disabled=i<=1;next.disabled=i>=hits;random.hidden=hits<2;
    prev.onclick=()=>i>1&&go(nth(i-1));
    next.onclick=()=>i<hits&&go(nth(i+1));
    random.title='Random matching type in this family';
    random.onclick=()=>{const k=1+Math.floor(Math.random()*(hits-1));go(nth(k>=i?k+1:k));};
    prev.title='Previous matching type';
    next.title='Next matching type';
    const at=$('type-input');
    const item=data.cells?.findLast(c=>c[1]<=n);
    const current=item?n-item[1]+1:n;
    at.innerHTML='<div class="ff-pager">'+(item?.[0]==='bare'?'Bare dodecahedron':
      '<label>Type <input aria-label="Original type number" inputmode="numeric"></label>')+
      '<label>Match <input aria-label="Match number in family" inputmode="numeric"> of '+fmt(hits)+'</label></div>';
    const inputs=at.querySelectorAll('input');
    if(inputs.length>1)inputs[0].title=item?'Original type number in this cell':'Original type number in this family';
    inputs[inputs.length-1].title='Position among all matching types in this family';
    if(inputs.length>1)AtlasUI.setNumber(inputs[0],current,item?item[2]:data.size,v=>{
      const id=n+v-current;
      if(allow(id))go(id);else inputs[0].value=fmt(current);
    });
    AtlasUI.setNumber(inputs[inputs.length-1],i,hits,v=>go(nth(v)));
  }
  function bind(openLink,openFirst){
    open=openLink;
    const reset=()=>{
      $('status').hidden=true;
      if($('tiles').getAttribute('aria-pressed')==='true')View.switchTo(false);
      if(family>=6)openFirst();else go(nth(1));
      View.reset();
    };
    const navigate=()=>{
      const n=ordinal(location.hash);
      if(!ok(n)||!openLink(location.hash))reset();
    };
    $('reset').title='First matching type in this family';
    $('reset').onclick=reset;window.addEventListener('hashchange',navigate);
    navigate();
  }
  function apply(a,b){
    const dest=url(location.href,a,b);
    if(dest!==location.href)location.assign(dest);
    else $('ff-dialog')?.close();
  }
  function empty(error){
    const main=document.querySelector('main');
    main.hidden=true;
    const msg=document.createElement('section');msg.className='ff-empty';
    msg.innerHTML='<h1>'+(error?'Could not load the face index':'No matches in '+(family===14?'Infinite':names[family-1]))+'</h1><p>'+
      (error?'Try again or clear the filter.':overall?fmt(overall)+(overall===1?' matching type':' matching types')+' in other families.':'No Atlas types meet all these conditions.')+
      '</p><div><button type="button">'+(error?'Retry':'Edit faces')+'</button><a href="'+url('classification.html')+'">Classification</a><button type="button">Clear filter</button></div>';
    main.before(msg);
    msg.querySelector('button').onclick=()=>error?location.reload():dialog();
    msg.querySelector('button:last-child').onclick=()=>apply(0,0);
    $('copy').hidden=true;
  }
  function launch(fn){
    if(!active)return fn();
    if(!hits)return empty();
    const header=document.querySelector('#families .heading .muted')||document.querySelector('#chooser .heading .muted');
    if(header)header.textContent=fmt(hits)+(hits===1?' match':' matches');
    if(family===14||hits===data.size)return fn();
    document.body.classList.add('ff-loading');
    build().then(()=>{
      document.body.classList.remove('ff-loading');fn();
    }).catch(e=>{console.error(e);document.body.classList.remove('ff-loading');empty(true);});
  }

  const digits='⁰¹²³⁴⁵⁶⁷⁸⁹';
  const power=n=>[...String(n)].map(i=>digits[i]).join('');
  function word(i){
    const runs=[];
    for(const v of words[i]){
      if(v===runs.at(-1)?.[0])runs.at(-1)[1]++;
      else runs.push([v,1]);
    }
    return runs.map(([k,n])=>k+(n>1?power(n):'')).join(' · ');
  }
  const poly={3:'Triangle',4:'Rectangle',5:'Pentagon',6:'Hexagon',7:'Heptagon',8:'Octagon',9:'Nonagon',10:'Decagon',11:'11-gon',12:'12-gon',16:'16-gon',20:'20-gon'};
  function title(i){
    const n=words[i].length,w=labels[i];
    if(w==='A')return 'Parallelogram · A';
    if(w==='Z')return 'Trapezoid · Z';
    if(w==='B')return 'Mixed pentagon · B';
    if(/^C\d/.test(w))return poly[n];
    if(w.length>2)return w[0].toUpperCase()+w.slice(1);
    return poly[n]+' · '+w;
  }
  const regular=[27,26,24,22,21,20,19,18,17],mixed=[23,25,16,11,3,12,14,4,13,15,1,2,6,10,0,9,7,8,5];
  const icon='<svg aria-hidden="true" width="18" height="18" viewBox="0 0 20 20" stroke="currentColor" stroke-width="1.6" fill="none" stroke-linecap="round"><path d="M2 5h16M2 10h16M2 15h16"/><g fill="white"><circle cx="6" cy="5" r="2"/><circle cx="14" cy="10" r="2"/><circle cx="8" cy="15" r="2"/></g></svg>';
  function outline(i){
    // Mark each corner of mixed faces. Several exterior turns are only 12°.
    const corners=mixed.includes(i)?shapes[i].map(([x,y])=>
      '<circle cx="'+x+'" cy="'+y+'" r="34"/>').join(''):'';
    return '<svg aria-hidden="true" viewBox="-55 -55 1110 1110"><polygon points="'+
      shapes[i].join(' ')+'" stroke-width="31" stroke-linejoin="round"/>'+corners+'</svg>';
  }
  const selections=(a,b)=>[...regular,...mixed].filter(i=>(a|b)&(1<<i));
  const desc=(a,b)=>selections(a,b).map(i=>title(i)+' '+word(i)+' '+(a&(1<<i)?'in':'out')).join(', ');
  function dialog(){
    let el=$('ff-dialog');
    if(!el){
      el=document.createElement('dialog');el.id='ff-dialog';
      el.setAttribute('aria-labelledby','ff-name');
      const row=i=>'<div class="ff-row" data-bit="'+i+'">'+outline(i)+'<div><b>'+title(i)+'</b><span>'+word(i)+'</span></div>'+
        '<div role="radiogroup" aria-label="'+title(i)+' '+word(i)+'">'+['In','Any','Out'].map((name,j)=>
          '<label><input type="radio" name="face-'+i+'" value="'+(1-j)+'"><span>'+name+'</span></label>').join('')+'</div></div>';
      el.innerHTML='<form method="dialog"><div class="ff-top"><div><h2 id="ff-name">Filter by face</h2>'+
        '<p><b>In</b> requires at least one. <b>Out</b> excludes it. <b>Any</b> leaves it unrestricted.</p></div>'+
        '<button type="button" aria-label="Close face filter" class="ff-x">×</button></div>'+
        '<div class="ff-scroll"><section><h3>Equiangular faces <span>9</span><button type="button" class="ff-jump">Mixed faces ↓</button></h3>'+regular.map(row).join('')+
        '<aside>Each label <i>k</i> stands for 180° − 360°/<i>k</i>. Superscripts count repetitions. Words are read cyclically in either direction. The drawings show examples. Only whole faces count, even when Tiles is on.</aside>'+
        '<aside><b>Infinite</b> allows every <i>n</i> ≥ 3 when all faces are set to Any. With any condition active, every face of the body must also appear in this list.</aside></section>'+
        '<section><h3>Mixed faces <span>19</span><button type="button" class="ff-jump">Equiangular ↑</button></h3>'+mixed.map(row).join('')+'</section></div>'+
        '<div class="ff-bottom"><div aria-live="polite"><strong></strong><small></small></div><button type="button" id="ff-clear">Clear all</button>'+
        '<button type="submit" class="ff-primary">Apply filter</button></div></form>';
      document.body.append(el);
      el.querySelector('.ff-x').onclick=()=>el.close();
      const scroll=el.querySelector('.ff-scroll'),sections=scroll.querySelectorAll('section');
      const jumps=el.querySelectorAll('.ff-jump');
      jumps.forEach((btn,j)=>btn.onclick=()=>{
        scroll.scrollTop=sections[1-j].offsetTop;
        jumps[1-j].focus({preventScroll:true});
      });
      el.addEventListener('click',e=>{if(e.target===el)el.close();});
    }
    let a=inside,b=outside;
    function update(){
      const list=families.map((d,f)=>d?count(f,a,b):0),size=sum(list);
      const more=InfiniteFamilies.matches(a,b),combined=size+(more?.length||0);
      el.querySelector('.ff-bottom strong').textContent=more?
        fmt(combined)+(combined===1?' matching type':' matching types'):fmt(size)+' finite types + 4 infinite families';
      const local=family>0&&family<=13?fmt(list[family])+' in this family · ':'';
      el.querySelector('.ff-bottom small').textContent=more?
        local+(family&&family!==14?'':fmt(size)+' in the finite census · ')+more.length+' in Infinite':
        local+'Infinite allows every n ≥ 3';
      $('ff-clear').disabled=!(a|b);
    }
    function fill(){
      for(const row of el.querySelectorAll('.ff-row')){
        const bit=1<<row.dataset.bit;
        row.querySelector('input[value="'+(a&bit?1:b&bit?-1:0)+'"]').checked=true;
      }
      update();
    }
    el.onchange=e=>{
      const t=e.target,bit=1<<t.closest('.ff-row').dataset.bit;
      a=(a&~bit)|(+t.value===1?bit:0);b=(b&~bit)|(+t.value===-1?bit:0);update();
    };
    $('ff-clear').onclick=()=>{a=b=0;fill();};
    el.querySelector('form').onsubmit=e=>{e.preventDefault();el.close();apply(a,b);};
    fill();el.showModal();
    el.querySelector('.ff-scroll').scrollTop=0;
  }
  function mount(){
    const box=document.createElement('div');box.className='ff-box';
    const chosen=selections(inside,outside);
    box.innerHTML='<button class="ff-show" aria-haspopup="dialog">'+icon+'Faces'+(active?'<b>'+chosen.length+'</b>':'')+'</button>'+
      (active?'<button class="ff-reset" aria-label="Clear face filter" title="Clear face filter">×</button>':'');
    const button=box.firstChild;
    button.onclick=dialog;
    button.title='Filter by face'+(active?' · '+desc(inside,outside):'');
    if(active)box.lastChild.onclick=()=>apply(0,0);
    if(family){
      document.querySelector('header .actions').prepend(box);
      if(active)document.querySelector('.atlas-index').title='Classification of '+fmt(overall)+' matching types';
      for(const [i,a] of [...document.querySelectorAll('header nav a')].entries()){
        if(!active)continue;
        a.title=fmt(totals[i+1])+' matches';
        if(!totals[i+1]){
          a.removeAttribute('href');a.setAttribute('aria-disabled','true');
        }
      }
    }else{
      document.querySelector('.mast').insertBefore(box,$('viewer'));
      if(active){
        const line=document.createElement('div');
        line.className='ff-chips';
        for(const i of chosen){
          const btn=document.createElement('button'),bit=1<<i;
          btn.className=inside&bit?'ff-in':'ff-out';
          btn.innerHTML=outline(i)+(inside&bit?'In':'Out')+' · '+word(i)+' <span>×</span>';
          btn.title='Remove '+title(i)+' condition';
          btn.onclick=()=>apply(inside&~bit,outside&~bit);
          line.append(btn);
        }
        ($('infinite-index')||document.querySelector('.controls')).before(line);
      }
    }
    if(active){
      document.body.classList.add('ff-active');
      // All in-Atlas links, including links to parents created inside dialogs,
      // carry the same query. An unfiltered link remains independently usable.
      const decorate=a=>{
        if(!a.hasAttribute('href')||a.origin!==location.origin||a.hasAttribute('download'))return;
        if(!/\/(?:[\w-]+(?:\.html)?)?$/.test(a.pathname))return;
        a.href=url(a.href);
      };
      document.querySelectorAll('header a,.mast a').forEach(decorate);
      for(const action of ['click','auxclick','contextmenu'])document.addEventListener(action,e=>{
        const a=e.target.closest('a[href]');if(a)decorate(a);
      },true);
    }
  }
  mount();
  return {active,family,inside,outside,ok,rank,nth,range,allow,absolute,cell,hash,url,accepts,acceptsMesh,totals,total,overall,infinite,hits,launch,bind,pager,word,dialog};
})();

