// Apply the saved palette before the page paints, including on direct type links.
(() => {
  'use strict';
  const key='parquet.appearance',root=document.documentElement;
  const system=matchMedia('(prefers-color-scheme: dark)');
  const meta=document.querySelector('meta[name="theme-color"]');
  let preference,button;
  function read(){
    try{return localStorage.getItem(key);}catch{return preference;}
  }
  function set(value){
    preference=value;
    try{localStorage.setItem(key,value);}catch{}
    paint();
  }
  function paint(){
    const night=preference==='night'||(preference!=='light'&&system.matches);
    root.classList.toggle('night',night);
    if(meta)meta.content=night?'#111c27':'#f6f9fb';
    if(!button)return;
    button.title=night?'Switch to light mode':'Switch to night mode';
    button.setAttribute('aria-label',button.title);
    button.innerHTML='<svg width="19" height="19" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.75" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">'+
      (night?'<circle cx="12" cy="12" r="4.3"/><path d="M12 1.6v2.2M12 20.2v2.2M1.6 12h2.2M20.2 12h2.2M4.6 4.6l1.6 1.6m11.6 11.6 1.6 1.6m0-14.8-1.6 1.6M6.2 17.8l-1.6 1.6"/>':
       '<path d="M20.8 14.4A9.2 9.2 0 0 1 9.6 3.2a9.15 9.15 0 1 0 11.2 11.2Z"/>')+'</svg>';
  }
  const url=new URL(location.href),requested=url.searchParams.get('theme');
  if(requested==='night'||requested==='light'){
    set(requested);
    // Keep shared model links independent of the reader's appearance choice.
    url.searchParams.delete('theme');
    history.replaceState(history.state,'',url);
  }else{
    preference=read();
    paint();
  }
  function refresh(){preference=read();paint();}
  addEventListener('storage',e=>{if(e.key===key||e.key===null)refresh();});
  addEventListener('pageshow',e=>{if(e.persisted)refresh();});
  system.addEventListener('change',paint);
  document.addEventListener('DOMContentLoaded',()=>{
    button=document.createElement('button');
    button.type='button';
    button.id='theme-toggle';
    button.onclick=()=>set(root.classList.contains('night')?'light':'night');
    paint();
    document.querySelector('header .actions, .mast').append(button);
  });
})();
