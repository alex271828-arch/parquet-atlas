// Run with Playwright and Chrome against a local server for the Atlas dist directory.
const {chromium}=require('playwright'),assert=require('node:assert/strict');
const base=process.argv[2]||'http://127.0.0.1:8347/';
const index=new URL('classification.html',base).href;
async function main(){
 const b=await chromium.launch({channel:'chrome',headless:true});
 const errors=[];
 const create=async()=>{
   const p=await b.newPage({viewport:{width:1260,height:840}});
   p.on('pageerror',e=>errors.push([p.url(),e.message]));
   p.on('response',r=>{if(r.status()>=400)errors.push([r.url(),r.status()])});
   return p;
 };
 try{
   const page=await create();
   await page.goto(index);
   const all=await page.evaluate(()=>[...new Set([...document.querySelectorAll(".register a,.scroll a")].map(a=>a.href))]);
   const pages=Object.groupBy(all,link=>new URL(link).pathname);
   assert.equal(Object.keys(pages).length,13);
   const matrix=await page.evaluate(()=>{
     const ids=['seats','seams','joins','midpoint','br','bi','wheels','diamonds','one','empty','paths','triangles','prisms','cycles'];
     const num=e=>parseInt(e.textContent.replaceAll(',',''),10)||0;
     const data={};
     for(const id of ids){
        const t=document.querySelector('table[data-table="'+id+'"]');
        data[id]=[...t.tBodies[0].rows].map(tr=>[...tr.cells].map(c=>[num(c),c.firstElementChild?.getAttribute('href')]));
     }
     return data;
   });
   // A seam's first ordinal equals one plus the number of types in earlier
   // words in this exact pole column. Blank cells never get a model link.
   for(let p=0;p<3;p++){
      let n=1;
      for(const row of matrix.seams){
         const [q,link]=row[2+p];
         if(q){assert.equal(link,'rotundas.html#seam-'+p+'-'+n);n+=q;}
         else assert.equal(link,null);
      }
      assert.equal(n-1,matrix.joins[0][p+2][0]);
   }
   let examined=0;
   const jobs=Object.entries(pages);
   async function testGroup(){
     let p=await create();
     while(jobs.length){
       const [path,urls]=jobs.shift();
       for(const [i,url] of urls.entries()){
         const hash=new URL(url).hash;
         if(i===0)await p.goto(url);
         else await p.evaluate(h=>new Promise(resolve=>{
           window.addEventListener('hashchange',()=>resolve(true),{once:true});
           location.hash=h;
         }),hash);
         try{
           await p.waitForFunction(h=>{
             const n=document.querySelector('#type-input input')?.value.replaceAll(',','');
             if(location.hash!==h||!document.querySelector('#stats')?.textContent.trim()||!document.querySelector('header .atlas-index'))return false;
             if(h==='#bare')return document.querySelector('#bare').getAttribute('aria-pressed')==='true';
             if(n!==h.split('-').at(-1))return false;
             if(h.startsWith('#type-'))return true;
             let [r,c]=h.slice(1).split('-');
             if(/^\d+$/.test(r))return document.querySelector('[data-family][aria-pressed=true]')?.dataset.family===r+','+c;
             const j=['seam','rectangles0','rectangles1','trapezoids1','antiprism'].indexOf(r);
             return +document.querySelector('[data-cell][aria-pressed=true]')?.dataset.cell===j*3+Number(c);
           },hash,{timeout:4500,polling:15});
         }catch(e){throw new Error('Failed '+url+' observed '+p.url()+' '+await p.locator('#type-input').innerText()+' '+JSON.stringify(errors.slice(0,3)));}
         examined++;
       }
       console.log(path,urls.length,'verified');
     }
     await p.close();
   }
   await Promise.all(Array.from({length:3},()=>testGroup()));
   assert.equal(examined,all.length);
   assert.deepEqual(errors,[]);
   console.log('All',examined,'distinct viewer destinations OK');
 }finally{await b.close();}
}
main().catch(e=>{console.error(e);process.exitCode=1;});
