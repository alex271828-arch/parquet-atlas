// Run against the local Atlas. No browser code or generated geometry is used
// in the independent predictions. The reference finite inventory predates Infinite.
const {chromium}=require('playwright'),assert=require('node:assert/strict');
const {sets}=require('../tmp/face-filter-check.json'),{passes}=require('../tmp/final-pass.json');
const start='http://127.0.0.1:8347/';
const bit=k=>{const i=passes.indexOf(k);assert(i>=0,k);return 1<<i;};
const kinds=['prism','antiprism','end','middle'];
function model(kind,n){
  const C='C'+n,B='C'+(2*n);
  const [words,vef]=({
    prism:[[C,'C4'],[2*n,3*n,n+2]],
    antiprism:[[C,'C3'],[2*n,4*n,2*n+2]],
    end:[[C,B,'C3','Z'],[3*n,5*n,2*n+2]],
    middle:[[B,'Z'],[4*n,6*n,2*n+2]]
  })[kind];
  return {kind,n,words,vef,hash:'#'+kind+'-'+n};
}
const activeDomain=kinds.flatMap(kind=>Array.from({length:18},(_,i)=>model(kind,i+3))).filter(m=>m.words.every(w=>passes.includes(w)));
assert.equal(activeDomain.length,30);
function expected(a,b){
 const accept=mask=>(mask&a)===a&&!(mask&b);
 const all=activeDomain.filter(m=>accept(m.words.reduce((mask,w)=>mask|bit(w),0)));
 const finite=sets.reduce((n,[mask,k])=>n+(accept(mask)?k:0),0);
 return {a,b,all,finite,count:finite+all.length,query:'?faces='+a.toString(16)+'.'+b.toString(16)};
}
if(process.argv.includes('--exhaustive')){
 const fs=require('node:fs'),dist='output/dodecahedral-explorer/dist/';
 const js=key=>fs.readFileSync(dist+key+'.js','utf8');
 const m=new Function(js('face-index')+js('face-filters').split('const FaceFilter=')[0]+'return InfiniteFamilies.matches')();
 const relevant=[...new Set(activeDomain.flatMap(m=>m.words))],other=passes.filter(w=>!relevant.includes(w));
 assert.equal(relevant.length,10);assert.equal(other.length,18);
 const masks=activeDomain.map(({kind,n,words})=>({kind,n,mask:words.reduce((s,w)=>s|bit(w),0)}));
 let count=0;
 for(let i=0;i<3**relevant.length;i++){
  let a=0,b=0;
  for(let j=0,r=i;j<relevant.length;j++,r=Math.floor(r/3)){
    if(r%3===1)a|=bit(relevant[j]);
    if(r%3===2)b|=bit(relevant[j]);
  }
  for(let [x,y] of [[0,0],[0,bit(other[i%other.length])],[bit(other[i%other.length]),0]]){
    let p=a|x,q=b|y;
    const wanted=p||q?masks.filter(t=>(t.mask&p)===p&&!(t.mask&q)).map(({kind,n})=>({kind,n})):null;
    assert.deepEqual(m(p,q),wanted,'filter '+p.toString(16)+'.'+q.toString(16));count++;
  }
 }
 console.log('Passed',count,'combinations, exhausting the 10 relevant words × other-word states');
 process.exit();
}
const singles=passes.flatMap(w=>[expected(bit(w),0),expected(0,bit(w))]);
const compounds=[
 expected(0,0x81ffff),expected(0,0x81b7f5),
 expected(0,0xfffffff),expected(bit('C3')|bit('C6')|bit('Z'),0),
 expected(bit('C4')|bit('C8'),bit('Z')),expected(bit('C16'),bit('C3')),
 expected(bit('C8')|bit('Z'),bit('C3')),expected(bit('C8')|bit('C16'),0),
 expected(bit('C20'),bit('Z')|bit('C3')),expected(bit('C3'),bit('Z')|bit('C4')),
 expected(bit('A')|bit('Z'),bit('B')),expected(bit('C3')|bit('A'),bit('Z')),
 expected(bit('C4'),0xfffffff^bit('C4')),expected(bit('C3'),0xfffffff^bit('C3'))
];
assert.equal(compounds[0].count,197);
assert.equal(compounds[1].count,204);
if(process.argv.includes('--summary')){
 for(const q of singles.concat(compounds))console.log(q.query,q.finite,q.all.length,q.count);
 process.exit();
}
const failures=[],errors=[];
let pages=0,dialogs=0,pager=0,flags=0,scenarios=0;
function count(s){const t=/^\s*([0-9,]+)/.exec(s);return t?+t[1].replaceAll(',',''):NaN;}
function compare(actual,ref,reason){
 try{assert.deepEqual(actual,ref)}catch{throw Error(reason+' actual '+JSON.stringify(actual)+' expected '+JSON.stringify(ref));}
}
async function dialogue(page,expected){
 const dlg=page.locator('#ff-dialog');
 await page.locator('.ff-show').click();
 const label=await dlg.locator('.ff-bottom strong').innerText();
 compare(count(label),expected,'dialogue '+page.url().split('/').at(-1)+' '+label);
 await page.keyboard.press('Escape');dialogs++;
}
async function checkClass(page,q){
 await page.goto(start+'classification.html'+q.query);pages++;
 const snapshot=await page.evaluate(()=>{
   const inf=document.getElementById('infinite-index');
   const stat=document.querySelector('.stat strong')?.textContent;
   const hidden=el=>!el||el.hidden||el.closest('[hidden]')||el.classList.contains('ff-zero')||getComputedStyle(el).display==='none';
   const links=inf?[...inf.querySelectorAll('a[href][data-kind], [data-kind] a[href]')].filter(e=>!hidden(e)).map(e=>[e.closest('[data-kind]').dataset.kind,e.search,e.hash,[...e.querySelector('small').innerText.matchAll(/\d+/g)].map(m=>+m[0]),!!e.querySelector('svg polygon')]):[];
   const totals=['#byFamily','#byPass'].flatMap(id=>[
     +document.querySelector(id+' .grand strong').textContent.replaceAll(',',''),
     [...document.querySelectorAll(id+' .entry:not(.ff-zero) summary strong')].reduce((n,el)=>n+Number(el.textContent.replaceAll(',','')),0)
   ]);
   const viewer=document.querySelector('#viewer');
   return {stat,hidden:!!hidden(inf),links,totals,viewer:!viewer.hidden,controls:!document.querySelector('.controls').hidden};
 });
 compare(count(snapshot.stat),q.count,'classification total');
 compare(snapshot.hidden,!q.all.length,'classification block hidden');
 compare(snapshot.totals,Array(4).fill(q.finite),'finite subtotals by pass and family');
 compare(snapshot.viewer,!!q.count,'viewer link');
 compare(snapshot.controls,!!q.finite,'finite census controls');
 if(q.all.length){
   const wanted=kinds.map(k=>q.all.find(m=>m.kind===k)).filter(Boolean).map(m=>[m.kind,q.query,m.hash,q.all.filter(x=>x.kind===m.kind).map(x=>x.n),true]);
   compare(snapshot.links,wanted,'classification links');flags+=wanted.length;
 }
 await dialogue(page,q.count);
}
async function show(page,m){
 await page.waitForSelector('#stats strong');
 const current=await page.evaluate(()=>[location.hash,[...document.querySelectorAll('#stats strong')].map(c=>+c.textContent.replaceAll(',',''))]);
 compare(current,[m.hash,m.vef],'model identity and V E F');
}
async function checkInf(page,q){
 await page.goto(start+'infinite.html'+q.query);pages++;
 if(!q.all.length){
   await page.locator('.ff-empty').waitFor({state:'visible'});
   await dialogue(page,q.count);
   return;
 }
 await show(page,q.all[0]);
 await dialogue(page,q.count);
 const checks=await page.evaluate(([kinds,models])=>{
   const issues=[];
   const controls=[...document.querySelectorAll('.inf-family[data-kind]')].map(b=>[b.dataset.kind,b.disabled]);
   const wanted=kinds.map(k=>[k,!models.some(m=>m.kind===k)]);
   if(JSON.stringify(controls)!==JSON.stringify(wanted))issues.push(['family buttons',controls,wanted]);
   const $=x=>document.getElementById(x);
   const stats=()=>[...document.querySelectorAll('#stats strong')].map(c=>+c.textContent.replaceAll(',',''));
   function verify(i,step){
     const m=models[i],before=JSON.stringify(issues),ns=models.filter(x=>x.kind===m.kind).map(x=>x.n);
     const actual=[location.hash,stats(),[...document.querySelectorAll('#allowed-n button[data-n]')].map(b=>+b.dataset.n)];
     const expected=[m.hash,m.vef,ns];
     if(JSON.stringify(actual)!==JSON.stringify(expected))issues.push([step,i,actual,expected]);
     return JSON.stringify(issues)===before;
   }
   for(let i=0;i<models.length;i++){
     if(i)$('next').click();
     if(!verify(i,'next'))break;
   }
   for(let i=models.length-2;i>=0;i--){$('prev').click();if(!verify(i,'prev'))break}
   for(const kind of kinds){
     const first=models.find(m=>m.kind===kind);
     if(!first)continue;
     document.querySelector('.inf-family[data-kind="'+kind+'"]').click();
     const current=models.find(m=>m.hash===location.hash);
     if(current?.kind!==kind){issues.push(['pick',kind,location.hash]);continue;}
     const last=models.findLast(m=>m.kind===kind);
     document.querySelector('#allowed-n button[data-n="'+last.n+'"]')?.click();
     verify(models.indexOf(last),'pick n');
   }
   $('reset').click();verify(0,'reset');
   return issues;
 },[kinds,q.all]);
 compare(checks,[],'Infinite page');
 pager+=q.all.length;
}
(async()=>{
 const b=await chromium.launch({channel:'chrome',headless:true});
 const todo=process.argv.includes('--quick')?[singles[0],singles[1],singles.at(-2),...compounds.slice(0,4)]:singles.concat(compounds);
 try{
  if (!process.argv.includes('--skip-view')) {
   const v=await b.newPage({viewport:{width:1240,height:860},colorScheme:'dark'});
   v.setDefaultTimeout(4000);v.on('pageerror',e=>errors.push([v.url(),e.stack]));
   try{
    for(const kind of kinds){
      for(const n of [3,7,13,20,31,89]){
       const m=model(kind,n);
       await v.goto(start+'infinite.html'+(n===7?'?faces=0.0':'')+m.hash);
       await show(v,m);
      }
    }
    await v.goto(start+'infinite.html#prism-13');
    await show(v,model('prism',13));
    await v.locator('.ff-show').click();
    const out=v.locator('.ff-row[data-bit="0"] input[value="-1"]');
    await out.check();
    compare(count(await v.locator('.ff-bottom strong').innerText()),expected(0,1).count,'live filter prediction');
    await v.locator('.ff-primary').click();
    await v.waitForURL(u=>u.search==='?faces=0.1');
    await v.waitForSelector('#stats strong,.ff-empty');
    assert(!v.url().endsWith('#prism-13')||await v.locator('.ff-empty').isVisible(),'Excluded 13-gonal prism remained visible');
    console.log('24 direct unfiltered models and 13-gonal prism exclusion passed.');
   }catch(e){failures.push(e);console.log('direct links',v.url(),e.message.slice(0,300))}
   await v.close();
  }
  const run=async(i)=>{
    const p=await b.newPage({viewport:i===0?{width:390,height:844}:{width:1320,height:900},colorScheme:i===2?'dark':'light'});p.setDefaultTimeout(3000);
    p.on('pageerror',e=>errors.push([p.url(),e.stack]));p.on('response',r=>{if(r.status()>=400)errors.push([r.url(),r.status()])});
    while(todo.length&&failures.length<8){
      const q=todo.shift();
      try{
       if(!process.argv.includes('--skip-class'))await checkClass(p,q);
       if(!process.argv.includes('--skip-view'))await checkInf(p,q);
       scenarios++;
      }catch(e){const issue=[q.query,e.message.slice(0,600)];failures.push(issue);console.log(...issue);}
    }
    await p.close();
  };
  await Promise.all([run(0),run(1),run(2)]);
  console.log({scenarios,pages,dialogs,pager,flags,errors:errors.length,failures:failures.length});if(errors.length)console.log(errors.slice(0,3));
  if(failures.length||errors.length)process.exitCode=1;
 }finally{await b.close()}
})().catch(e=>{console.log(e);process.exitCode=1});
