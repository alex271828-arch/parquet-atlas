// Small orthographic views of the same models used by the viewer.
const InfiniteUI=(()=>{
  const colors={base:'#75baeb',section:'#65d3bd',square:'#c2e3f6',triangle:'#ffc582',trapezoid:'#baa4ec'};
  function preview(kind,n=5){
    const {vertices,faces}=InfiniteGeometry.build(kind,n);
    const c=Math.cos(.27),s=Math.sin(.27);
    const points=vertices.map(([x,y,z])=>[c*x-s*y,.43*(s*x+c*y)-.903*z]);
    const range=i=>{
      const v=points.map(p=>p[i]),min=Math.min(...v),max=Math.max(...v);
      return [(min+max)/2,max-min];
    };
    const [x,w]=range(0),[y,h]=range(1),scale=Math.min(74/w,56/h);
    const pix=points.map(([a,b])=>[(40+(a-x)*scale).toFixed(2),(31+(b-y)*scale).toFixed(2)]);
    let svg='<svg viewBox="0 0 80 62" aria-hidden="true" stroke="#244b68" stroke-linejoin="round" stroke-width="1.35">';
    for(const {v,role} of faces){
      const [[a,b],[d,e],[g,h]]=v.map(i=>points[i]);
      if((d-a)*(h-b)<=(g-a)*(e-b))continue;
      const poly=v.map(i=>pix[i].join(',')).join(' ');
      svg+='<polygon fill="'+colors[role]+'" points="'+poly+'"/>';
      const shade=(role==='base'||role==='section')?0.02:.18*(1+v.reduce((m,i)=>m+points[i][0],0)/v.length);
      svg+='<polygon fill="#113e62" fill-opacity="'+shade.toFixed(2)+'" stroke="none" points="'+poly+'"/>';
    }
    return svg+'</svg>';
  }
  return {preview,colors};
})();
