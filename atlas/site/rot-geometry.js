// A realization of the labelled map, using the certified rotunda normal fans.
// The metric is selected uniquely by a strictly convex objective on edge lengths.
const RotGeometry = (() => {
  'use strict';
  const phi = (1 + Math.sqrt(5))/2, h = 1/Math.sqrt(5);
  const range = (n, f) => Array.from({length:n}, (_, i) => f(i));
  const dot = (a,b) => a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
  const cross = (a,b) => [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]];
  const add = (a,b,t=1) => [a[0]+t*b[0], a[1]+t*b[1], a[2]+t*b[2]];
  const unit = a => { const r=Math.sqrt(dot(a,a)); return a.map(v=>v/r); };
  const polar = (i, z, r=1) => [r*Math.cos(i*Math.PI/20), r*Math.sin(i*Math.PI/20), z];
  const edgeKey = (a,b) => a<b ? 200*a+b : 200*b+a;

  // Indices 0..19 are the rim points, 100..119 the wheel contacts.
  function template(core) {
    const seam=core.kind==='seam', anti=core.kind==='antiprism';
    const delta=core.kind.endsWith('1') ? 1 : 0;
    const shifts=new Set([...core.R,...core.S]);
    const faces=[];
    const facet=(v, n, kind, extra={})=>faces.push({v,normal:unit(n),kind,...extra});
    for (let side=0; side<2; ++side) {
      const z=side ? -1 : 1, offset=side*(anti ? 2 : 4*delta);
      const top=range(5,i=>100+side*10+i), mid=top.map(x=>x+5);
      const pole=[0,0,z];
      const p=range(5,i=>polar(offset+8*i,z*h,2*h));
      const q=range(5,i=>polar(offset+8*i+4,-z*h,2*h));
      const rim=k=>seam ? k%10 : 10*side+(k+side*delta)%10;
      const at=i=>20+5*side+i;
      const move=k=>seam && shifts.has(at(Math.floor(k/2)%5)) ? rim(k)+10 : rim(k);
      const kind=side?'lower':'upper';
      facet(top,pole,kind,{node:30+side, side});
      for (let i=0;i<5;++i) {
        const j=(i+1)%5, before=(i+4)%5, a=2*i, b=a+1, c=a+2;
        const n=add(p[i],p[j]);
        facet([top[i],top[j],mid[i]],add(n,pole),'facet',{side});
        facet([top[i],mid[i],move(b),move(a),mid[before]],p[i],kind,{node:at(i),side});
        const triangle=[mid[i]];
        if (move(c)!==rim(c)) triangle.push(move(c));
        triangle.push(rim(c),rim(b));
        if (move(b)!==rim(b)) triangle.push(move(b));
        facet(triangle,add(n,q[i]),'facet',{side});
        if (move(a)!==rim(a)) {
          facet([a,b,move(b),move(a)],add(p[i],add(q[i],q[before])),'join',{shift:at(i)});
        }
      }
    }
    if (anti) {
      const radius=2*Math.sin(Math.PI/10);
      const height=Math.sqrt(radius*radius-4*Math.sin(Math.PI/20)**2);
      const point=k=>k<10 ? polar(4*k-2,height/2) : polar(4*(k-10),-height/2);
      for (let i=0;i<10;++i) {
        const j=(i+1)%10;
        for (const v of [[i,j,i+10],[j,i+10,j+10]]) {
          const [a,b,c]=v.map(point);
          const n=cross(add(b,a,-1),add(c,a,-1));
          facet(v,dot(n,a)>0?n:n.map(x=>-x),'join');
        }
      }
    } else if (!seam) {
      const slope=core.kind==='trapezoids1' ? Math.sin(Math.PI/10)/phi : 0;
      for (let i=0;i<10;++i) {
        const j=(i+1)%10;
        facet([i,j,j+10,i+10],polar(4*i,i%2?-slope:slope),'join');
      }
    }
    return faces;
  }

  // Each open contact gets two vertices, one on each incident panel. Restoring
  // a panel first splits its incident contacts and then identifies its vertices.
  function surface(core, mask) {
    const raw=template(core), R=new Set(core.R), panels=new Map(), restored=new Map();
    for (const {v,node} of raw) if (node!=null) {
      v.forEach((u,i)=>{
        panels.set(edgeKey(u,v[(i+1)%v.length]),node);
        if (R.has(node)) restored.set(u,node);
      });
    }
    const vertices=new Map(), ends=new Map(), tips=[];
    function endpoint(v,panel) {
      let key=v, tip;
      if (v>=100) {
        if (R.has(panel)) tip=panel;
        else if (restored.has(v) || (mask & (1<<(v-100)))) key=100*v+panel;
      } else tip=restored.get(v);
      if (tip!=null) key=tip;
      if (!vertices.has(key)) {
        const id=vertices.size;
        vertices.set(key,id);
        if (tip!=null) tips.push({node:tip,v:id});
        if (v>=100 && (mask & (1<<(v-100)))) {
          if (!ends.has(v)) ends.set(v,[]);
          ends.get(v).push(id);
        }
      }
      return vertices.get(key);
    }
    const faces=raw.filter(f=>!R.has(f.node)).map(face=>{
      const ring=face.v, v=[];
      for (let i=0;i<ring.length;++i) {
        const a=ring[i], b=ring[(i+1)%ring.length], panel=panels.get(edgeKey(a,b));
        for (const u of [endpoint(a,panel), endpoint(b,panel)]) {
          if (v[v.length-1]!==u) v.push(u);
        }
      }
      if (v[v.length-1]===v[0]) v.pop();
      return {...face,v};
    });
    const opened=Array.from(ends,([v,pair])=>({site:v-100,v:pair})).sort((a,b)=>a.site-b.site);
    return {faces,opened,tips,n:vertices.size};
  }

  // Each directed edge has tangent proportional to the cross product of the
  // two incident normals. Use one length variable per undirected edge.
  function frame(faces) {
    const edges=[], map=new Map();
    const edge=(a,b)=>map.get(edgeKey(a,b));
    for (const f of faces) f.v.forEach((a,i,v)=>{
      const b=v[(i+1)%v.length];
      if (!edge(a,b)) {
        const entry={index:edges.length,a,b,left:f};
        map.set(edgeKey(a,b),entry);
        edges.push(entry);
      } else edge(a,b).right=f;
    });
    const across=(f,a,b)=>{
      const e=edge(a,b);
      return (e.left===f?e.right:e.left).normal;
    };
    const equations=[];
    for (const f of faces) {
      const {v,normal:n}=f, m=v.length;
      if (dot(n,cross(across(f,v[m-1],v[0]),across(f,v[0],v[1])))<0) v.reverse();
      const span=v.map((a,i)=>edge(a,v[(i+1)%m]));
      const tangents=v.map((a,i)=>{
        const t=unit(cross(n,across(f,a,v[(i+1)%m])));
        if (a===span[i].a) span[i].t=t;
        return t;
      });
      f.angles=tangents.map((t,i)=>Math.round(2*Math.PI/Math.acos(dot(t,tangents[(i+m-1)%m]))));
      // Planar closure in the basis 1, exp(2*pi*i/k). The recurrence has
      // coefficients in Q(sqrt(5)). All triangle remnants use the hexagon basis.
      const k=f.angles[0]===5?5:f.angles[0]===4?4:6;
      const coefficient=k===5?phi-1:k===4?0:1;
      const x=new Float64Array(edges.length), y=new Float64Array(edges.length);
      let u=1,w=0;
      for(let i=0;i<m;++i) {
        x[span[i].index]=u;
        y[span[i].index]=w;
        const steps=k/f.angles[(i+1)%m];
        for(let j=0;j<steps;++j) [u,w]=[-w,u+coefficient*w];
      }
      equations.push(x,y);
    }
    return {edges,equations};
  }

  // Gauss-Jordan reduction with partial pivoting. The columns of N span all
  // edge-length assignments that close every face.
  function kernel(rows) {
    const m=rows.length, n=rows[0].length, basic=[], free=[];
    for (let i=0; i<n; ++i) {
      const r=basic.length;
      let best=r, magnitude=0;
      for(let j=r;j<m;++j) if (Math.abs(rows[j][i])>magnitude) {
        magnitude=Math.abs(rows[j][i]);
        best=j;
      }
      if(magnitude<1e-9) {free.push(i); continue;}
      basic.push(i);
      const p=rows[best], z=p[i];
      rows[best]=rows[r]; rows[r]=p;
      for (let k=0;k<n;++k) p[k]/=z;
      for(let j=0;j<m;++j) if (j!==r) {
        const row=rows[j], t=row[i];
        if (Math.abs(t)>1e-13) for(let k=0;k<n;++k) row[k]-=t*p[k];
      }
    }
    const N=range(n,()=>new Float64Array(free.length));
    free.forEach((j,k)=>{
      N[j][k]=1;
      basic.forEach((i,r)=>{ N[i][k]=-rows[r][j]; });
    });
    return N;
  }

  function cholesky(M,b) {
    const n=b.length;
    for(let i=0;i<n;++i) {
      for(let j=0;j<=i;++j) {
        let value=M[i][j];
        for(let k=0;k<j;++k) value-=M[i][k]*M[j][k];
        if(j===i) M[i][j]=Math.sqrt(value);
        else { M[i][j]=value/M[j][j]; b[i]-=M[i][j]*b[j]; }
      }
      b[i]/=M[i][i];
    }
    for(let i=n-1;i>=0;--i) {
      for(let j=i+1;j<n;++j) b[i]-=M[j][i]*b[j];
      b[i]/=M[i][i];
    }
    return b;
  }

  // First find an interior point by minimizing sum (L^2/2 - log L)
  // subject to L in col(N). This step preserves every symmetry. Solve
  // the smooth dual by damped Newton, restricting g to the orthogonal
  // complement of col(N). All iterates have strictly positive lengths.
  function lengths(N) {
    const n=N.length, d=N[0].length;
    const g=new Float64Array(n), L=new Float64Array(n).fill(1);
    let cost=n/2;
    const step=new Float64Array(n), w=new Float64Array(n);
    const M=range(d,()=>new Float64Array(d)), b=new Float64Array(d);
    for(let it=0;it<70;++it) {
      b.fill(0);
      for(const row of M) row.fill(0);
      for(let i=0;i<n;++i) {
        const row=N[i];
        w[i]=1+1/(L[i]*L[i]);
        for(let j=0;j<d;++j) {
          const a=row[j]*w[i];
          if(!a) continue;
          b[j]+=a*L[i];
          for(let k=0;k<=j;++k) M[j][k]+=a*row[k];
        }
      }
      cholesky(M,b);
      let error=0, slope=0;
      for(let i=0;i<n;++i) {
        let residual=L[i];
        for(let j=0;j<d;++j) residual-=N[i][j]*b[j];
        error=Math.max(error,Math.abs(residual));
        step[i]=w[i]*residual;
        slope+=step[i]*residual;
      }
      if (error<1e-10) return refine(N,b.slice(),M,b);
      let scale=1;
      while(true) {
        let trial=0;
        for(let i=0;i<n;++i) {
          const t=g[i]+scale*step[i];
          const v=t>0?2/(Math.sqrt(t*t+4)+t):(Math.sqrt(t*t+4)-t)/2;
          trial+=v*v/2+Math.log(v);
        }
        if(trial<=cost-.01*scale*slope+1e-12 || scale<1e-8) {
          cost=trial;
          for(let i=0;i<n;++i) {
            const t=(g[i]+=scale*step[i]);
            L[i]=t>0?2/(Math.sqrt(t*t+4)+t):(Math.sqrt(t*t+4)-t)/2;
          }
          break;
        }
        scale/=2;
      }
    }
    throw new Error('The selected contacts do not admit positive edge lengths.');
  }

  // Refine inside the closure subspace by minimizing sum(L^4 + L^-4).
  // This gives short openings more visual weight in asymmetric examples.
  function refine(N, coordinates, M, b) {
    const n=N.length, d=coordinates.length;
    const L=new Float64Array(n), delta=new Float64Array(n);
    function lift(v, out) {
      for(let i=0;i<n;++i) {
        let x=0;
        for(let j=0;j<d;++j) x+=N[i][j]*v[j];
        out[i]=x;
      }
    }
    function cost(scale) {
      let result=0;
      for(let i=0;i<n;++i) {
        const v=L[i]+scale*delta[i];
        if(!(v>0)) return Infinity;
        const a=v*v*v*v;
        result+=a+1/a;
      }
      return result;
    }
    lift(coordinates,L);
    for(let it=0;it<42;++it) {
      b.fill(0);
      for(const row of M) row.fill(0);
      for(let i=0;i<n;++i) {
        const v=L[i], v2=v*v, q=1/(v2*v2*v2);
        const slope=v*(q-v2), weight=3*v2+5*q;
        const row=N[i];
        for(let j=0;j<d;++j) {
          if(!row[j]) continue;
          b[j]+=slope*row[j];
          const a=weight*row[j];
          for(let k=0;k<=j;++k) M[j][k]+=a*row[k];
        }
      }
      cholesky(M,b);
      lift(b,delta);
      let scale=1, maxStep=0;
      for(let i=0;i<n;++i) maxStep=Math.max(maxStep,Math.abs(delta[i]));
      if(maxStep<1e-10) break;
      const previous=cost(0);
      while(!(cost(scale)<previous)) {
        scale/=2;
        if (scale<1e-7) return L;
      }
      for(let i=0;i<d;++i) coordinates[i]+=scale*b[i];
      lift(coordinates,L);
    }
    return L;
  }

  function realize({faces,opened,tips,n}) {
    const {edges,equations}=frame(faces);
    const L=lengths(kernel(equations));
    const graph=range(n,()=>[]);
    for(const {a,b,index,t} of edges) {
      graph[a].push([b,t,L[index]]);
      graph[b].push([a,t,-L[index]]);
    }
    const points=Array(n), queue=[0];
    points[0]=[0,0,0];
    for (const a of queue) {
      for(const [b,t,length] of graph[a]) if(!points[b]) {
        points[b]=add(points[a],t,length);
        queue.push(b);
      }
    }
    const center=points.reduce((p,v)=>add(p,v,1/n),[0,0,0]);
    const vertices=points.map(v=>add(v,center,-1));
    return {vertices,faces,opened,tips};
  }
  const build=(core,mask)=>realize(surface(core,mask));
  return {build,realize,surface};
})();
