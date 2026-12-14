// Four families in the Parquet Atlas. The parent has unit edges and
// horizontal bases. A face corner labelled k measures 180° − 360°/k.
const InfiniteGeometry=(()=>{
  'use strict';
  function model(vertices,faces){
    return {vertices,faces,opened:[],tips:[],viewDirection:[.61,-1,.65],viewTilt:-.12};
  }

  function build(kind,n){
    const prism=kind==='prism',end=kind==='end',middle=kind==='middle';
    if(!(prism||end||middle||kind==='antiprism')||!Number.isSafeInteger(n)||n<3)
      throw new RangeError('Invalid family or base size');

    // The offset of the top ring is a half-step for antiprisms. A lateral
    // edge then has horizontal projection 2R sin(a/2) = 1/(2 cos(a/2)).
    const a=Math.PI/n, R=1/(2*Math.sin(a));
    const h=prism?1:Math.sqrt(1-1/(4*Math.cos(a/2)**2));
    const z=h/(middle?6:end?4:2);
    const ring=offset=>Array.from({length:n},(_,i)=>{
      const theta=(2*i+offset)*a;
      return [R*Math.cos(theta),R*Math.sin(theta)];
    });
    const bottom=ring(0),top=prism?bottom:ring(1);

    // At height t, traverse both sloping edges that end at each upper
    // vertex. The new rim turns by π/n at every step, with sides 1−t, t.
    function section(t){
      const out=[];
      for(let i=0;i<n;i++){
        const [x,y]=top[i];
        for(const [u,v] of [bottom[i],bottom[(i+1)%n]])
          out.push([(1-t)*u+t*x,(1-t)*v+t*y]);
      }
      return out;
    }
    const low=middle?section(1/3):bottom;
    const high=middle?section(2/3):end?section(1/2):top;
    const vertices=low.map(([x,y])=>[x,y,-z]).concat(high.map(([x,y])=>[x,y,z]));
    const L=i=>i%low.length, H=i=>low.length+i%high.length;
    const faces=[];
    function add(role,v){
      // Traverse every trapezoid starting with its long base. Its two
      // parallel sides have lengths 2s and s, with both legs of length s.
      const angles=role==='trapezoid'?[3,3,6,6]:Array(v.length).fill(v.length);
      faces.push({v,angles,role});
    }
    add(middle?'section':'base',low.map((_,i)=>L(low.length-i)));
    add(end||middle?'section':'base',high.map((_,i)=>H(i)));
    // Each sector contains one square or the two panels obtained from a
    // pair of successive antiprism triangles. All cycles point outwards.
    for(let i=0;i<n;i++){
      const j=2*i;
      if(prism){
        add('square',[L(i),L(i+1),H(i+1),H(i)]);
      }else if(end){
        add('trapezoid',[L(i),L(i+1),H(j+1),H(j)]);
        add('triangle',[H(j+2),H(j+1),L(i+1)]);
      }else if(middle){
        add('trapezoid',[L(j),L(j+1),H(j+1),H(j)]);
        add('trapezoid',[H(j+2),H(j+1),L(j+1),L(j+2)]);
      }else{
        add('triangle',[L(i),L(i+1),H(i)]);
        add('triangle',[H(i+1),H(i),L(i+1)]);
      }
    }
    return model(vertices,faces);
  }

  // At high n the spacing of rim vertices falls below the display resolution.
  // Sample actual parent columns on a unit circumradius, retaining the true
  // thickness, twist and cut heights. Only use these loops for display. Their
  // sample edges do not represent the face cycles, counts or lengths.
  function overview(kind,n){
    const N=Number(n), samples=1024;
    const prism=kind==='prism',end=kind==='end',middle=kind==='middle';
    // For an n beyond floating-point range the limiting thickness is zero.
    const a=Math.PI/N, step=2*Math.sin(a);
    const h=step*(prism?1:Math.sqrt(1-1/(4*Math.cos(a/2)**2)));
    const z=h/(middle?6:end?4:2);
    const vertices=[],faces=[];
    function cap(t,height,upper){
      const cut=t!==0&&t!==1, v=[];
      for(let i=0;i<samples;i++){
        const fraction=i/samples;
        const theta=2*Math.PI*(Number.isFinite(N)?Math.round(fraction*N)/N:fraction);
        const phi=prism?theta:theta+a;
        v.push(vertices.length);
        vertices.push([(1-t)*Math.cos(theta)+t*Math.cos(phi),
          (1-t)*Math.sin(theta)+t*Math.sin(phi),height]);
      }
      if(!upper)v.reverse();
      faces.push({v,role:cut?'section':'base',sides:cut?2n*n:n});
    }
    cap(middle?1/3:0,-z,false);
    cap(middle?2/3:end?1/2:1,z,true);
    return {...model(vertices,faces),overview:true};
  }

  // A convex solid projects to the convex hull of its projected vertices.
  // Draw the band once behind the caps, avoiding thousands of overlapping
  // edge strokes. At exactly edge-on the hull can reduce to a segment.
  function silhouette(ctx,project,mesh){
    const points=mesh.vertices.map(project).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
    function chain(){
      const path=[];
      for(const p of points){
        while(path.length>=2){
          const a=path[path.length-2],b=path[path.length-1];
          if((b[0]-a[0])*(p[1]-a[1])>(b[1]-a[1])*(p[0]-a[0]))break;
          path.pop();
        }
        path.push(p);
      }
      path.pop();
      return path;
    }
    const bottom=chain();
    points.reverse();
    const outline=bottom.concat(chain());
    ctx.save();
    ctx.beginPath();
    for(const [x,y] of outline)ctx.lineTo(x,y);
    ctx.closePath();
    ctx.strokeStyle=ctx.fillStyle='#478ba9';
    ctx.lineWidth=1.1;
    ctx.lineJoin='round';
    ctx.fill();
    ctx.stroke();
    ctx.restore();
  }
  return {build,overview,silhouette};
})();
