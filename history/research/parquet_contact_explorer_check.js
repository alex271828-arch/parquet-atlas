// Check the staged or live contact catalogue using the viewer's own diagrams,
// symmetry actions, opening rules and numerical model packs.
const fs=require('fs'),assert=require('node:assert/strict'),vm=require('vm'),path=require('node:path');
const dist=path.resolve(__dirname,'../output/dodecahedral-explorer/dist');
const script=name=>fs.readFileSync(path.join(dist,name),'utf8');

module.exports=function check({family,map,shapes,expected,checkState},dir=process.argv[2]||dist){
  const read=name=>fs.readFileSync(path.join(dir,name),'utf8');
  const W=vm.runInNewContext([read(family+'-data.js'),script('wheel-index.js'),'Wheels;'].join('\n'));
  const {templates,cores,types,mesh,count,labelled,rules,available}=W;
  let dialog;
  const AtlasUI={
    plur:(n,label)=>n+' '+label+(n===1?'':'s'),
    modal:(title,html)=>{dialog=title+' '+html;}
  };
  const diagram=vm.runInNewContext(['form-diagram.js','contact-patterns.js',family+'-map.js']
    .map(script).concat(map+';').join('\n'),{Wheels:W,AtlasUI});
  assert(W[family]&&!W.one&&!W.diamonds&&W.paths!==W.triangles);
  // Shape tuples give row, template, form, core and type counts, first type and edge order.
  const total=col=>shapes.reduce((a,row)=>a+row[col],0);
  assert.equal(templates.length,total(2));
  assert.equal(new Set(templates.map(t=>t.id)).size,total(2));
  assert.equal(new Set(templates.map(t=>t.template_id)).size,total(1));
  assert.equal(cores.length,total(3));
  assert.equal(types.length,total(4)+1);
  let faceCount=0;
  for(const [shape,parents,forms,nCores,size,first,edges] of shapes){
    const list=templates.filter(t=>t.shape===shape);
    assert.equal(new Set(list.map(t=>t.template_id)).size,parents);
    assert.equal(list.length,forms);
    assert.equal(list[0].first,first);
    assert.equal(list.reduce((s,t)=>s+t.cores.length,0),nCores);
    assert.equal(list.reduce((s,t)=>s+t.size,0),size);
    for(const t of list)assert.equal(t.names.join(' '),edges);
  }
  const rows=read(family+'.csv').trim().split(/\r?\n/);
  assert.equal(rows.length,types.length);
  assert.equal(rows[0],'index,shape,template,form,core,tips,openings,core_id,type_id,pass');
  const sub=(a,b)=>a.map((v,j)=>v-b[j]);
  const dot=(a,b)=>a.reduce((s,v,i)=>s+b[i]*v,0);
  const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
  const unit=a=>a.map(x=>x/Math.hypot(...a));
  let maxCos=0,maxPlane=0,minSlack=Infinity,all=0,states=0;
  const seen=new Set(),sectors={};
  let edits=0,proposals=0,restricted=0,placements=0,forcedOpen=0,forcedClosed=0,fullOnly=0;
  const reachable=new Set(),coreIds=new Set();
  const openCores=new Set(),closedCores=new Set(),pairedCores=new Set();
  for(const t of templates) {
    const data=JSON.parse(read(family+'/'+t.number+'.json'));
    assert.equal(data.length,t.cores.length);
    // Check the displayed labels and contact positions on the planar drawing.
    assert.equal(t.xy.length,new Set(t.faces.flatMap(([ring])=>ring)).size);
    assert(t.xy.every(p=>p.length===2&&p.every(x=>0<=x&&x<=1)));
    assert(t.faces[t.outer]&&!t.nodes.includes(t.outer));
    assert(!/NaN|undefined/.test(diagram.card(t)+diagram.tipSummary(t)));
    for(const i of t.nodes)assert(t.faces[i][1].every(x=>x===5));
    for(const [i,[a,b]] of t.edges.entries()){
      const shared=t.faces[t.nodes[a]][0].filter(v=>t.faces[t.nodes[b]][0].includes(v));
      assert.equal(shared.length,1);
      assert.equal(shared[0],t.points[i]);
    }
    for(const {p,e} of t.actions){
      for(const action of [p,e])assert.deepEqual(new Set(action),new Set(action.keys()));
    }
    for(const [i,g] of data.entries()){
      assert(!coreIds.has(g.id));
      coreIds.add(g.id);
      assert.equal(g.info.length,t.cores[i].masks.length);
    }
    assert.equal(t.full_only,!t.placements.has(0));
    if(t.full_only)fullOnly++;
    const mask=str=>[...str].reduce((m,c)=>m|(1<<t.labels.indexOf(c)),0);
    assert.equal(mask(t.eligible),t.allowed);
    const maxima=t.maximal.map(mask);
    const expected=[...t.placements.keys()].filter(m=>![...t.placements.keys()].some(n=>m!==n&&(m&n)===m));
    assert.deepEqual(new Set(maxima),new Set(expected));
    for(let m=0;m<1<<t.labels.length;m++){
      const valid=t.full_only?m===mask(t.eligible):maxima.some(a=>(m&~a)===0);
      assert.equal(t.placements.has(m),valid,'Tip rules on form '+t.number+' mask '+m);
    }
    for(const [tips,{c,g}] of t.placements){
      for(const [r,block] of c.blocks)for(const n of block){
        const open=W.move(types[n].open,g.e);
        const s=labelled(n,tips,open);
        assert.equal(s.n,n);
        assert.equal(s.tips,tips);
        assert.equal(s.open,open);
        assert.equal(count(open),r);
        reachable.add(n);
      }
      const a=available(t,tips);
      placements++;
      const {positive,pairs}=rules({t,c,tips});
      for(const p of positive){
        assert.equal(count(p),1);
        assert.equal(p&~a,0);
      }
      for(const [p,q] of pairs){
        assert.equal((p|q)&~a,0);
        assert.equal(count(q),1);
        if(p){
          assert.equal(count(p),1);
          assert.equal(p&q,0);
          pairedCores.add(c.number);
        }
      }
      for(let k=a;;k=(k-1)&a){
        const valid=positive.every(x=>k&x)&&pairs.every(([p,q])=>!!(k&p)===!!(k&q));
        assert.equal(t.lookup.has(W.key(tips,k)),valid);
        if(!k)break;
      }
    }
    for(const s of t.lookup.values()){
      const {n,tips,open,c,idx}=s;
      const slots=available(t,tips),limits=rules(s);
      diagram.tipRules(s);
      assert(dialog.includes('Form '+t.number)&&!/NaN|undefined/.test(dialog));
      diagram.explain(s,limits,slots);
      assert(dialog.includes('Core '+c.number)&&!/NaN|undefined/.test(dialog));
      const linked=limits.pairs.filter(([a,b])=>a&&b).reduce((m,[a,b])=>m|a|b,0);
      if(linked){
        // Both catalogues have at most one equality class on each core.
        const chain=W.bits(t.names,linked).map(name=>'ℓ('+name+')').join(' = ');
        assert(dialog.includes(chain));
      }
      function edit(node,site) {
        const choices=new Map(),first=W.nearest(s,node,site,choices);
        const want=tips^(node===null?0:1<<node),change=open^(site===null?0:1<<site);
        const exact=t.lookup.get(W.key(want,change));
        assert.equal(first,choices.values().next().value);
        // Compare the complete result set against all legal labelled states in
        // this form, ranking by changed tips and then changed contacts.
        let best=Infinity;
        const cost=q=>(1+t.edges.length)*count(q.tips^want)+count(q.open^change);
        const ids=new Set();
        for(const q of t.lookup.values()){
          if(site!==null?(q.tips!==tips||((q.open^change)>>site&1)):((q.tips^want)>>node&1))continue;
          const distance=cost(q);
          if(distance<best){best=distance;ids.clear();}
          if(distance===best)ids.add(q.n);
        }
        assert.deepEqual(new Set(choices.keys()),ids);
        if(!first){
          assert(site!==null);
          if(open>>site&1){
            assert(rules(s).positive.includes(1<<site));
            openCores.add(c.number);
            forcedOpen++;
          }else{
            assert(rules(s).pairs.some(([p,q])=>p===0&&q===1<<site));
            closedCores.add(c.number);
            forcedClosed++;
          }
          return;
        }
        if(exact)assert.equal(first,exact);
        else proposals++;
        if(first.tips!==want){
          assert(node!==null && !t.placements.has(want));
          restricted++;
        }
        for(const [id,next] of choices){
          assert.equal(cost(next),best);
          assert.equal(next.n,id);
          if(site!==null){
            assert.equal(next.tips,want);
            assert.equal((next.open^change)&(1<<site),0);
          }else assert.equal((next.tips^want)&(1<<node),0);
        }
        edits++;
      }
      for(const i of t.edges.keys())if(available(t,tips)>>i&1)edit(null,i);
      for(const i of t.nodes.keys())if((t.allowed&~t.required)>>i&1)edit(i,null);
      assert.equal(labelled(n,tips,open),s);assert.equal(types[n].c,c);
      for(const action of t.actions){
        const tips2=W.move(tips,action.p),open2=W.move(open,action.e);
        assert.equal(t.lookup.get(W.key(tips2,open2))?.n,n);
      }
      assert.equal(types[n].idx,idx);
      const {vertices:v,faces,opened,tips:marks}=mesh(s,data);
      for(const draw of [diagram.graph,diagram.anatomy]){
        const svg=draw(t,tips,open,true);
        assert(!/NaN|undefined/.test(svg));
        assert.equal((svg.match(/role="button"/g)||[]).length,
          count(available(t,tips))+count(t.allowed&~t.required));
        for(const [i,name] of t.names.entries()){
          if(!((available(t,tips)>>i)&1))continue;
          const locked=!W.nearest(s,null,i);
          const on=(open>>i)&1;
          const label=locked?name+' must stay '+(on?'open.':'closed.'):(on?'Close ':'Open ')+name;
          assert(svg.includes('aria-label="'+label+'"'));
        }
      }
      assert.equal(faces.length,t.faces.length-count(tips));
      assert.equal(new Set(faces.map(f=>f.templateFace)).size,faces.length);
      assert.equal(opened.length,count(open));
      assert.equal(marks.length,count(tips));
      assert.equal(opened.reduce((m,e)=>m|(1<<e.site),0),open);
      assert.equal(marks.reduce((m,x)=>m|(1<<x.node),0),tips);
      for(const tip of marks){
        const around=faces.filter(f=>f.v.includes(tip.v));
        assert.equal(around.length,5);
        assert(around.every(f=>f.angles[f.v.indexOf(tip.v)]===3));
      }
      assert.equal(open&~available(t,tips),0);
      assert(v.every(p=>p.length===3&&p.every(Number.isFinite)));
      // Closed sites join the two indicated pentagons at precisely one vertex.
      for(const [i,[a,b]] of t.edges.entries()){
        const u=faces.find(f=>f.node===a),w=faces.find(f=>f.node===b);
        if(available(t,tips)>>i&1){
          assert(u&&w);
          assert.equal(u.v.filter(j=>w.v.includes(j)).length,(open>>i&1)?0:1);
        }else assert(!u||!w);
      }
      const edges=new Set();
      for(const f of faces){
        const p=f.v.map(i=>v[i]), l=p.length;
        assert.equal(f.angles.length,l);
        assert.equal(new Set(f.v).size,l);
        assert(l>=3);
        const z=unit(cross(sub(p[1],p[0]),sub(p[2],p[0])));
        f.normal=z;
        assert(diagram.colors[diagram.category(f.angles,f.node,t,f.templateFace)]);
        for(let i=0;i<l;i++){
          const a=unit(sub(p[(i+l-1)%l],p[i])),b=unit(sub(p[(i+1)%l],p[i]));
          maxCos=Math.max(maxCos,Math.abs(dot(a,b)+Math.cos(2*Math.PI/f.angles[i])));
          assert(dot(cross(b,a),z)>0);
          const edge=f.v[i]+','+f.v[(i+1)%l];
          assert(!edges.has(edge));
          edges.add(edge);
        }
        for(const [i,r] of v.entries()) {
          const error=dot(sub(p[0],r),z);
          if(f.v.includes(i))maxPlane=Math.max(maxPlane,Math.abs(error));
          else minSlack=Math.min(minSlack,error);
        }
      }
      const eye=diagram.direction({vertices:v,faces,tips:marks});
      assert(Math.abs(Math.hypot(...eye)-1)<1e-10);
      if(checkState)checkState({W,diagram,s,faces,slots});
      assert.equal(edges.size/2,v.length+faces.length-2);
      for(const e of edges)assert(edges.has(e.split(',').reverse().join(',')));
      for(const {site,v:[a,b]} of opened) {
        assert(edges.has(a+','+b));
        const [u,w]=t.edges[site].map(i=>faces.find(f=>f.node===i));
        assert(u.v.includes(a)&&w.v.includes(b)||u.v.includes(b)&&w.v.includes(a));
      }
      // Here every nontrivial pair is an equality of opening lengths.
      // This includes the three correlated sites on the symmetric triangle.
      const lengths=new Map(opened.map(({site,v:[a,b]})=>[1<<site,Math.hypot(...sub(v[a],v[b]))]));
      for(const [a,b] of rules(s).pairs){
        assert(Math.abs((lengths.get(a)||0)-(lengths.get(b)||0))<1e-6);
      }
      assert(maxCos<1e-6&&maxPlane<1e-6&&minSlack>1e-4,'Bad geometry '+n);
      states++;
      if(types[n]!==s)continue;
      faceCount+=faces.length;
      const [uid,sector]=data[c.index].info[idx];
      const row=[n,t.shape,t.template,t.number,c.number,W.bits([...t.labels],tips).join(''),
                 W.bits(t.names,open).join(' '),data[c.index].id,uid,sector].join(',');
      assert.equal(rows[n],row);
      assert(!seen.has(uid));seen.add(uid);
      sectors[sector]=(sectors[sector]||0)+1;all++;
    }
  }
  assert.equal(all,total(4));
  assert.equal(seen.size,all);
  assert.equal(coreIds.size,total(3));
  assert.equal(reachable.size,all);
  const stats={placements,states,fullOnly,edits,proposals,restricted,forcedOpen,forcedClosed,faceCount,
    openCores:openCores.size,closedCores:closedCores.size,pairedCores:pairedCores.size,sectors};
  assert.deepEqual(stats,expected);
  console.log({family,all,...stats,maxCos,maxPlane,minSlack});
};
