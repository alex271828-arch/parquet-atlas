// Run after the mask generators against the served Atlas dist.
const {chromium}=require('playwright'),assert=require('node:assert/strict'),fs=require('fs'),path=require('path');
const base=process.argv[2]||'http://127.0.0.1:8347/';
const tmp=path.join(__dirname,'../tmp');
const read=name=>JSON.parse(fs.readFileSync(path.join(tmp,name+'.json')));
const ledger=read('final-pass'),inventory=read('face-filter-check');
const pages=['','rotundas','icosahedron','beveled','beveled-cuts','wheels','diamonds','one-diamond','no-contacts','paths','triangles','prisms','cycles'];
const hex=n=>n.toString(16);
const url=(a,b,page='classification')=>new URL(page+'?faces='+hex(a)+'.'+hex(b),base).href;
async function test(){
 const b=await chromium.launch({channel:'chrome',headless:true}),errors=[];
 const make=async()=>{
   const p=await b.newPage({viewport:{width:1280,height:860}});
   p.setDefaultTimeout(5000);
   p.on('pageerror',e=>errors.push([p.url(),e.stack]));
   p.on('response',r=>{if(r.status()>=400)errors.push([r.url(),r.status()])});
   return p;
 };
 const queries=[];
 for(let j=0;j<28;j++){
   const bit=2**j;
   queries.push([bit,bit-1,ledger.rows.map(row=>row[j])],[bit,0,inventory.occurrences[j]],[0,bit,53319718-inventory.occurrences[j]]);
 }
 queries.push([0,0xfffffff,0],[0x400000,0x10000],[0x1100000,0x8800000]);
 try{
  const run=async()=>{
   const page=await make();
   while(queries.length){
    const [a,d,expected]=queries.shift();
    await page.goto(url(a,d));
    const out=await page.evaluate(()=>{
      const num=c=>+c.textContent.replace(/,/g,'')||0;
      const sum=arr=>arr.reduce((a,b)=>a+b,0);
      const visible=el=>!el.classList.contains('ff-zero');
      const issues=[];
      const list=panel=>[...document.querySelectorAll(panel+' details.entry')].map(el=>visible(el)?num(el.querySelector('summary strong')):0);
      const fam=list('#byFamily'),pass=list('#byPass');
      const n=num(document.querySelector('#byFamily .grand strong'));
      const infinite=[...document.querySelectorAll('#infinite-index a small')].reduce((s,label)=>s+label.textContent.split(',').length,0);
      if(num(document.querySelector('.stat strong'))!==n+infinite)issues.push('Combined total');
      if(sum(fam)!==n||sum(pass)!==n)issues.push('Total');
      for(const t of document.querySelectorAll('table[data-table]')){
        const rows=[...t.tBodies[0].rows].filter(visible),foot=t.tFoot.rows[0],head=t.tHead.rows[0];
        for(let i=1;i<head.cells.length;i++){
          if(!num(foot.cells[i])||head.cells[i].textContent==='Templates')continue;
          if(sum(rows.map(r=>num(r.cells[i])))!==num(foot.cells[i]))issues.push(t.dataset.table+' column '+i);
        }
        const expected=t.closest('details.entry');
        if(expected && !['seams'].includes(t.dataset.table) && num(foot.lastElementChild)!==num(expected.querySelector('summary strong')))issues.push(t.dataset.table+' subtotal');
      }
      for(const e of document.querySelectorAll('table a,summary a')){
        if(e.search!==location.search||!e.hash||e.closest('.ff-zero'))issues.push(e.href);
      }
      return {n,fam,pass,issues:issues.slice(0,4)};
    });
    assert.deepEqual(out.issues,[],page.url());
    if(Array.isArray(expected))assert.deepEqual(out.fam,expected,page.url());
    else assert.equal(out.n,expected??inventory.sets.reduce((n,[mask,k])=>n+((mask&a)===a&&!(mask&d)?k:0),0),page.url());
   }
   await page.close();
  };
  await Promise.all([run(),run(),run()]);
  console.log('All 28 first-face partitions, each single-word inclusion and exclusion, compound and empty cases passed.');
  const p=await make();
  for(const [a,d] of [[0,65536],[65536,0],[2097152,0],[0,1]]){
    await p.goto(url(a,d));
    const links=await p.evaluate(()=>[...new Set([...document.querySelectorAll('.entry a,.scroll a')].map(e=>e.href))]);
    const jobs=Object.entries(Object.groupBy(links,link=>new URL(link).pathname));
    let checked=0;
    async function view(){
     const v=await make();
     while(jobs.length){
      const [route,urls]=jobs.shift();
      const f=pages.indexOf(route.slice(1).replace(/\.html$/,''))+1;
      assert(f>0);
      const raw=fs.readFileSync(path.join(tmp,'filter-'+f+'.bin'));
      await v.goto(urls[0]);
      await v.waitForSelector('.ff-pager');
      const cells=await v.evaluate(()=>FaceIndex.families[FaceFilter.family].cells);
      for(const [i,href] of urls.entries()){
        const h=new URL(href).hash;
        let n=+h.split('-').at(-1);
        if(h==='#bare')n=raw.length/4;
        else if(cells)n+=cells.find(c=>c[0]===h.slice(1,h.lastIndexOf('-')))[1]-1;
        const mask=raw.readUInt32LE(4*(n-1));
        assert.equal(mask&a,a,href);assert.equal(mask&d,0,href);
        if(i)await v.evaluate(h=>new Promise(resolve=>{
          window.addEventListener('hashchange',()=>resolve(true),{once:true});location.hash=h;
        }),h);
        await v.waitForFunction(([n,h])=>{
          const rank=+document.querySelector('.ff-pager input:last-of-type[aria-label="Match number in family"]').value.replaceAll(',','');
          return location.hash===h && FaceFilter.nth(rank)===n && !!document.querySelector('#stats').textContent.trim();
        },[n,h],{polling:12}).catch(e=>{throw Error('Did not open '+href+' '+JSON.stringify(errors.slice(0,2)));});
        checked++;
      }
     }
     await v.close();
    }
    await Promise.all([view(),view(),view()]);
    console.log(hex(a)+'.'+hex(d),checked,'filtered destinations verified.');
  }
  assert.deepEqual(errors,[]);
 }finally{await b.close();}
}
test().catch(e=>{console.error(e);process.exitCode=1;});
