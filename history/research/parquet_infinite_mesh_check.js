const fs=require('node:fs'),assert=require('node:assert/strict');
const source=fs.readFileSync('output/dodecahedral-explorer/dist/infinite-geometry.js','utf8');
const build=new Function(source+';return InfiniteGeometry.build;')();
const sub=(a,b)=>a.map((x,i)=>x-b[i]);
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const norm=a=>Math.sqrt(dot(a,a));
const unit=a=>{const n=norm(a);return a.map(x=>x/n)};
const near=(x,target,eps=1e-9)=>assert(Math.abs(x-target)<eps,'expected '+target+' got '+x);
let nchecked=0,edgecount=0;
for(const kind of ['prism','antiprism','end','middle'])for(const n of [...Array.from({length:80},(_,i)=>i+3),113,317,761,1536,4096]){
 const {vertices:v,faces:f}=build(kind,n);
 const edges=new Set(),verts=new Set(),words={};
 for(const {v:loop,angles,role} of f){
   const m=loop.length;
   assert.equal(m,angles.length);
   const a=v[loop[0]],b=v[loop[1]],c=v[loop[2]],normal=unit(cross(sub(b,a),sub(c,a)));
   assert(dot(a,normal)>0);
   if(n<=9||n===13||n===20||n===53)for(const pt of v)assert(dot(sub(pt,a),normal)<=1e-8);
   const side=[];
   for(let i=0;i<m;i++){
    const h=loop[(i+m-1)%m],j=loop[i],k=loop[(i+1)%m];
    verts.add(j);assert(!edges.has(j+','+k));edges.add(j+','+k);
    const u=sub(v[h],v[j]),w=sub(v[k],v[j]);
    const angle=Math.acos(dot(unit(u),unit(w)));
    near(angle,Math.PI-2*Math.PI/angles[i],5e-9);
    near(dot(sub(v[j],a),normal),0,1e-6);
    side.push(norm(w));
   }
   const word=angles.every(x=>x===m)?'C'+m:angles.join(',')==='3,3,6,6'?'Z':null;
   assert(word);
   words[word]=(words[word]||0)+1;
   if(word==='Z'){
    const s=kind==='middle'?1/3:1/2;
    side.forEach((x,i)=>near(x,i?s:2*s));
   }else if(kind==='middle'){
    near(Math.min(...side),1/3);
    side.forEach((x,i)=>near(x,i%2?1-side[0]:side[0]));
   }
   else side.forEach(x=>near(x,kind==='end'&&role!=='base'?.5:1));
 }
 for(const e of edges){const [a,b]=e.split(',');assert(edges.has(b+','+a));}
 assert.equal(verts.size,v.length);
 assert.equal(v.length-edges.size/2+f.length,2);
 const expected={};
 const add=(w,i)=>expected[w]=(expected[w]||0)+i;
 if(kind==='prism'){add('C'+n,2);add('C4',n)}
 if(kind==='antiprism'){add('C'+n,2);add('C3',2*n)}
 if(kind==='end'){add('C'+n,1);add('C'+(2*n),1);add('C3',n);add('Z',n)}
 if(kind==='middle'){add('C'+(2*n),2);add('Z',2*n)}
 assert.deepEqual(words,expected);
 nchecked++;edgecount+=edges.size/2;
}
console.log(nchecked,'models,',edgecount,'undirected edges checked');
