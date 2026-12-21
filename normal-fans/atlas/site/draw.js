// Orthographic views in one moving frame. All paths use the actual wall
// directions. Arc segments on the same straight path share a primal edge id.
(() => {
  'use strict';
  const {cross,unit,scale,diff,plus,norm,dot,rotate,blend,clamp,spin}=Geometry;
  const dark=()=>document.documentElement.dataset.theme==='dark';
  const rgb=c=>'rgb('+c.map(Math.round).join(',')+')';
  function surface(canvas,small=false) {
    const w=canvas.clientWidth,h=canvas.clientHeight;
    const ratio=Math.min(3,Math.max(small?2:1.5,window.devicePixelRatio||1));
    if(!w||!h) return null;
    const W=Math.round(w*ratio),H=Math.round(h*ratio);
    if(canvas.width!==W||canvas.height!==H){canvas.width=W;canvas.height=H;}
    const c=canvas.getContext('2d');
    c.setTransform(W/w,0,0,H/h,W/2,H/2);
    c.clearRect(-w/2,-h/2,w,h);
    c.lineCap='round';c.lineJoin='round';
    return {c,w,h,R:Math.min(w,h)*(small?.47:.451)};
  }
  function path(c,p,closed=false) {
    c.beginPath(); c.moveTo(...p[0]); for(let i=1;i<p.length;i++) c.lineTo(...p[i]);
    if(closed)c.closePath();
  }
  function stroke(c,p,color,width,dash=[]) {
    path(c,p); c.strokeStyle=color;c.lineWidth=width;c.setLineDash(dash);c.stroke();c.setLineDash([]);
  }
  function disc(c,x,y,r,color) {
    c.beginPath();c.arc(x,y,r,0,2*Math.PI);c.fillStyle=color;c.fill();
  }
  function arc(a,b,R,tiny) {
    if (a[2]<-1e-8 && b[2]<-1e-8) return null;
    if(a[2]<0 && b[2]>=0) a=unit(blend(a,b,a[2]/(a[2]-b[2])));
    if(b[2]<0 && a[2]>=0) b=unit(blend(b,a,b[2]/(b[2]-a[2])));
    const n=tiny?5:Math.max(5,Math.ceil(34*Math.acos(clamp(dot(a,b),-1,1))));
    const pts=[];
    for(let i=0;i<=n;i++) {
      const p=unit(blend(a,b,i/n));
      pts.push([p[0]*R,-p[1]*R]);
    }
    return pts;
  }
  function distance(x,y,ps) {
    let z=Infinity;
    for(let i=1;i<ps.length;i++) {
      const [a,b]=ps[i-1],u=ps[i][0]-a,v=ps[i][1]-b;
      const t=clamp(((x-a)*u+(y-b)*v)/(u*u+v*v||1),0,1);
      z=Math.min(z,(x-a-t*u)**2+(y-b-t*v)**2);
    }
    return Math.sqrt(z);
  }
  // Each terminal ray of a site bisects a 120 degree corner. Construct
  // the sector in the tangent plane and project it with the rotating fan.
  function sector(c,a,b,R,night) {
    if(a[2]<.13)return;
    const y=unit(cross(a,b)),x=cross(y,a);
    const radius=Math.min(.095,.4*Math.acos(clamp(dot(a,b),-1,1)));
    const pts=[[R*a[0],-R*a[1]]];
    for(let j=-6;j<=6;j++){
      const t=j*Math.PI/18;
      const v=plus(scale(x,Math.cos(t)),scale(y,Math.sin(t)));
      const p=plus(scale(a,Math.cos(radius)),scale(v,Math.sin(radius)));
      pts.push([R*p[0],-R*p[1]]);
    }
    path(c,pts,true);
    c.fillStyle=night?'rgba(255,153,186,.46)':'rgba(202,54,100,.26)';
    c.fill();
  }
  function globe(c,R,tiny) {
    const night=dark(),g=c.createRadialGradient(-R*.32,-R*.43,0,-.08*R,-.07*R,1.13*R);
    for(const [i,col] of (night?[[0,'#355d65'],[.65,'#263e4b'],[1,'#112830']]:
      [[0,'#ffffff'],[.5,'#f1faf8'],[.81,'#d6eae8'],[.96,'#b3d3d3'],[1,'#9dc4c7']])) g.addColorStop(i,col);
    disc(c,0,0,R,g); c.strokeStyle=night?'#82aeb5':'#60828a';c.lineWidth=tiny?.8:1.15;c.stroke();
  }
  const thumbFrame=spin([[1,0,0],[0,1,0],[0,0,1]],-.36,.21);
  function thumbnail(canvas,host,active,frame=thumbFrame,marked=null,large=false) {
    const s=surface(canvas,true);if(!s) return;
    const {c,R}=s;
    globe(c,R,!large);
    const nodes=(marked?marked.xyz:host.normals).map(n=>rotate(frame,n));
    const line=dark()?'#b0dcdc':'#235864';
    const width=large?1.45:active.length>115?.74:.94;
    function draw([a,b],color,w,dash) {
      const p=arc(nodes[a],nodes[b],R,!large);
      if(p)stroke(c,p,color,w,dash);
    }
    // A domino component uses a single coordinate frame, including the
    // endpoints of spokes that have disappeared from the current fan.
    if(marked){
      for(const edge of marked.e)draw(edge,line,width);
      for(const edge of marked.removed)draw(edge,dark()?'#cbced9':'#617883',large?1.45:.9,large?[4,4]:[1.6,2]);
      for(const edge of marked.added)draw(edge,dark()?'#ffb183':'#bb4215',large?3.2:1.8);
    }else{
      for(const i of active)draw(host.edges[i],line,width);
    }
  }
  class Viewer {
    constructor(sphere,solid,describe) {
      this.canvases=[sphere,solid];this.describe=describe;this.hits=new Map();
      this.observer=new ResizeObserver(()=>this.schedule());
      for(const cv of this.canvases) {
        this.observer.observe(cv);
        cv.onpointerdown=e=>{
          if(e.button!==0||this.drag)return;
          this.drag={id:e.pointerId,x:e.clientX,y:e.clientY,moved:false};
          this.hover=null;cv.setPointerCapture(e.pointerId);this.schedule();
        };
        cv.onpointermove=e=>{
          const d=this.drag;
          if(d) {
            if(d.id!==e.pointerId)return;
            const a=e.clientX-d.x,b=e.clientY-d.y;
            if(!d.moved && Math.hypot(a,b)<2)return;
            d.moved=true;
            const sc=Math.PI/(Math.min(cv.clientWidth,cv.clientHeight)*this.zoom);
            this.turn(a*sc,-b*sc);d.x=e.clientX;d.y=e.clientY;
          } else if(e.pointerType!=='touch') this.point(cv,e);
        };
        cv.onpointerup=e=>{if(this.drag&&!this.drag.moved) this.point(cv,e);this.drag=null;};
        cv.onlostpointercapture=()=>{this.drag=null;};
        cv.onpointerleave=e=>{if(e.pointerType!=='touch'&&!this.drag)this.highlight(null);};
        cv.onkeydown=e=>{
          const d={ArrowLeft:[-1,0],ArrowRight:[1,0],ArrowUp:[0,1],ArrowDown:[0,-1]}[e.key];
          if(d){e.preventDefault();this.turn(d[0]*.18,d[1]*.18);}
          if(e.key==='Home'){e.preventDefault();this.reset();}
        };
      }
      this.zoom=1;
    }
    point(cv,e) {
      const box=cv.getBoundingClientRect(),x=e.clientX-box.left-box.width/2,y=e.clientY-box.top-box.height/2;
      let near=8,winner=null;
      for(const h of this.hits.get(cv)||[]) {
        const d=distance(x,y,h.pts);
        if(d<near){near=d;winner=h;}
      }
      this.highlight(winner);
    }
    highlight(o) {
      if(o?.key===this.hover?.key && o?.site===this.hover?.site) return;
      this.hover=o;this.describe(o,this.model);this.schedule();
    }
    spotlight(mask) {this.focus=mask;this.schedule();}
    set(h,p,model,stage,reset) {
      this.host=h;this.place=p;this.model=model;this.stage=stage;
      this.hover=null;this.focus=0;this.describe(null,model);
      if(reset||!this.mat)this.reset();
      this.schedule();
    }
    reset() {this.mat=Geometry.lookAt(this.host,this.place,this.model?.m||0);this.zoom=1;this.schedule();}
    turn(x,y) {this.mat=spin(this.mat,x,y);this.highlight(null);this.schedule();}
    zoomBy(q) {this.zoom=clamp(this.zoom+q,.6,2.6);this.schedule();}
    schedule(){
      if(this.rid) return;
      this.rid=requestAnimationFrame(()=>{this.rid=0;this.draw();});
    }
    draw() {
      if(!this.model)return;
      const nodes=this.host.normals.map(v=>rotate(this.mat,v));
      this.sphere(nodes);
      if(this.model.valid) this.poly(nodes);
    }
    hot(o) {
      return (o.key!=null&&this.hover?.key===o.key)||
        (o.site>=0&&((this.hover?.key==null&&this.hover?.site===o.site)||(this.focus&(1<<o.site))));
    }
    sphere(N) {
      const cv=this.canvases[0],s=surface(cv);
      if(!s)return;
      const {c}=s,R=s.R*this.zoom,f=clamp(s.R/160,.72,1.23),a=this.model,night=dark();
      const color=night?'#d2eded':'#153f4a',live=night?'#ffb859':'#e67319',guide=night?'#81bcff':'#3379b5';
      const hits=[];this.hits.set(cv,hits);
      globe(c,R);
      for(const [k,detail] of Object.entries(a.details)) if(this.hot({site:+k})) {
        for(const [i,j] of detail.ports) sector(c,N[i],N[j],R,night);
      }
      const arcs=[];
      for(const i of this.host.active) {
        const [u,v]=this.host.edges[i],site=a.sites[i];
        const preview=site>=0&&((this.stage==='assembly'&&this.guides)||(this.focus&(1<<site)));
        const level=a.keep.has(i)?(site<0?1:3):(preview?2:0);
        if(!level&&!this.omitted) continue;
        const pts=arc(N[u],N[v],R,false);
        if(pts)arcs.push({pts,level,site,key:a.link[i]});
      }
      arcs.sort((x,y)=>x.level-y.level);
      for(const o of arcs) {
        if(o.level===0){stroke(c,o.pts,night?'#62808a':'#8ca5aa',1.1*f,[1.5,4]);continue;}
        if(o.level===1)stroke(c,o.pts,color,(a.active.length>105?1.35:1.73)*f);
        if(o.level===2)stroke(c,o.pts,guide,2.2*f,[4,4]);
        if(o.level===3)stroke(c,o.pts,live,4.1*f);
        hits.push(o);
      }
      N.forEach((p,i)=>{
        if(a.degree[i]>=3&&p[2]>.014)disc(c,R*p[0],-R*p[1],f*(a.active.length>105?1.9:2.65),color);
      });
      for(const o of hits) if(this.hot(o)){
        stroke(c,o.pts,'#fff',7*f);
        stroke(c,o.pts,'#ca3664',4.6*f,o.level===2?[5,4]:[]);
      }
      // Outline the future facet normal on a truncation guide. Only
      // restored stars get the solid node marker used on the actual fan.
      for(const [k,detail] of Object.entries(a.details)) {
        if(!this.kinds?.[k]?.startsWith('cap') || (a.m&(1<<k)))continue;
        const hot=this.hot({site:+k});
        if(!hot && !(this.stage==='assembly'&&this.guides))continue;
        const p=rotate(this.mat,detail.center);
        if(p[2]>.03) {
          disc(c,R*p[0],-R*p[1],3.6*f,night?'#172932':'#ffffff');
          c.strokeStyle=hot?'#ca3664':guide;c.lineWidth=1.6*f;c.stroke();
        }
      }
      if(this.stage!=='assembly'||!this.guides)return;
      const labels=[],fs=clamp(13*f,11,15);
      c.font='600 '+fs+'px system-ui';c.textAlign='center';c.textBaseline='middle';
      for(const [k,v] of Object.entries(a.centers)) {
        const p=rotate(this.mat,v);if(p[2]<.19)continue;
        const x=p[0]*R,y=-p[1]*R;
        const close=arcs.filter(o=>o.level>0&&o.pts.some(q=>Math.abs(q[0]-x)<46&&Math.abs(q[1]-y)<46));
        const rad=fs*(k.length===1?.72:.84);
        let best=null;
        for(const r of [fs*1.1,fs*1.38,fs*1.65]) for(let j=0;j<16;j++) {
          const u=x+r*Math.cos(Math.PI*j/8),w=y+r*Math.sin(Math.PI*j/8);
          if(Math.hypot(u,w)>R-rad||labels.some(([a,b])=>Math.hypot(u-a,w-b)<2.1*rad))continue;
          let d=rad*1.25;
          for(const l of close)d=Math.min(d,distance(u,w,l.pts));
          const score=d-.42*r;
          if(!best||best.score<score)best={u,w,score};
        }
        if(!best)continue;
        const {u,w}=best;labels.push([u,w]);
        const on=a.m&(1<<k),tint=this.hot({site:+k})?'#ca3664':on?live:guide;
        disc(c,u,w,rad,night?'#172932':'#ffffff');c.strokeStyle=tint;c.lineWidth=1.35;c.stroke();
        c.fillStyle=night?tint:on?'#ae4d0b':guide;c.fillText(k,u,w);
        hits.push({site:+k,pts:[[u-rad/2,w],[u+rad/2,w]]});
      }
    }
    poly(N) {
      const cv=this.canvases[1],s=surface(cv);if(!s)return;
      const {c}=s,a=this.model,f=clamp(s.R/160,.76,1.2),night=dark();
      const hits=[];this.hits.set(cv,hits);
      const points=a.xyz.map(p=>rotate(this.mat,p));
      // Keep even asymmetric solids centered in the viewport.
      const axis=k=>points.map(p=>p[k]);
      const bounds=k=>[Math.min(...axis(k)),Math.max(...axis(k))];
      const [left,right]=bounds(0),[lo,hi]=bounds(1);
      const R=s.R*this.zoom*Math.min(1.35,1.93/Math.max(right-left,hi-lo));
      const screen=points.map(p=>[R*(p[0]-(left+right)/2),-R*(p[1]-(lo+hi)/2)]);
      const light=unit([-.48,.7,.62]),gloss=unit(plus(light,[0,0,1]));
      const restored=night?'#ffc067':'#f08522',ink=night?'#0d2833':'#123843';
      const highlighted=this.focus | (this.hover?.key==null&&this.hover?.site>=0 ? 1<<this.hover.site : 0);
      for(const {i,vs,restored:added} of a.facets) {
        const n=N[i];if(n[2]<1e-9)continue;
        const t=clamp(.38+.62*dot(n,light),0,1),spec=Math.max(0,dot(n,gloss))**12;
        const col=added&highlighted?blend([155,40,79],[255,189,206],t):
          added?blend([174,78,12],[255,213,129],t):
          t<.46?blend([25,77,93],[54,153,162],t/.46):blend([54,153,162],[202,242,230],(t-.46)/.54);
        const shiny=blend(col,[246,255,252],.3*spec);
        const g=c.createLinearGradient(-R*.33,-R,R*.42,R);
        g.addColorStop(0,rgb(blend(shiny,[255,255,255],.14)));
        g.addColorStop(1,rgb(blend(shiny,[10,53,70],.18)));
        path(c,vs.map(k=>screen[k]),true);c.fillStyle=g;c.fill();
      }
      for(const l of a.lines.values()) {
        if(!l.nodes.some(d=>N[d][2]>1e-9))continue;
        const pts=[screen[l.u],screen[l.v]];
        if(norm([pts[0][0]-pts[1][0],pts[0][1]-pts[1][1]])<.1)continue;
        hits.push({key:l.key,pts,site:l.site});
      }
      for(const o of hits) stroke(c,o.pts,ink,(hits.length>70?1.22:1.55)*f);
      for(const o of hits) if(o.site>=0)stroke(c,o.pts,restored,4.2*f);
      for(const o of hits) if(this.hot(o)) {
        stroke(c,o.pts,'#fff',7*f);stroke(c,o.pts,'#ca3664',4.6*f);
      }
      // When a guide has no edge yet, show the vertex or edge that would be cut.
      for(const k of Object.keys(a.details)) {
        if(a.m&(1<<k)||!this.hot({site:+k}))continue;
        const p=this.place.extra[k];
        const ids=[...new Set(p.flatMap(i=>this.host.edges[i].slice(2)).map(i=>a.id[i]))];
        if(!a.facets.some(({i,vs})=>N[i][2]>1e-9&&ids.every(v=>vs.includes(v)))) continue;
        if(ids.length===1) {
          disc(c,...screen[ids[0]],6*f,'white');disc(c,...screen[ids[0]],4.2*f,'#ca3664');
        } else if(ids.length===2) stroke(c,ids.map(i=>screen[i]),'#ca3664',4.6*f);
      }
    }
  }
  window.PPDraw={Viewer,thumbnail,thumbFrame};
})();
