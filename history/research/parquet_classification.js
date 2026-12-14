// Native hrefs go directly to the correct viewer even on a new tab.
// Keep the expanded tables and scroll positions when returning to the index.
const foldList=[...document.querySelectorAll('details')];
const scrollList=[...document.querySelectorAll('.scroll')];
const lastTable='parquet.classification.v1';
const readSession=key=>{try{return JSON.parse(sessionStorage.getItem(key));}catch{return null;}};
function remember(){
  const state={view:buttons.findIndex(b=>b.getAttribute('aria-pressed')==='true'),open:foldList.flatMap((el,i)=>el.open?[i]:[]),
    y:scrollY,left:scrollList.flatMap((el,i)=>el.scrollLeft?[[i,el.scrollLeft]]:[])};
  history.replaceState({classification:state},'');
  try{sessionStorage.setItem(lastTable,JSON.stringify(state));}catch{}
}
function viewerLink(){
  const model=readSession('parquet.viewer');
  if(!model)return;
  try{
    const url=new URL(model);
    if(url.origin===location.origin && url.protocol===location.protocol &&
       [...document.querySelectorAll('#byFamily summary a,#infinite-index a')].some(a=>
       new URL(a.href).pathname.replace(/(index)?\.html$/,'')===url.pathname.replace(/(index)?\.html$/,''))){
      // A remembered type may come from a different filter.
      url.searchParams.delete('faces');
      const query=new URL(location.href).searchParams.get('faces');
      if(query)url.searchParams.set('faces',query);
      document.querySelector('#viewer').href=url.href;
    }
  }catch{}
}
document.addEventListener('click',e=>{
  if(e.target.closest('.register a,.scroll a,#infinite-index a,#viewer'))remember();
});
const saved=history.state?.classification || (location.hash==='#resume' && readSession(lastTable));
if(saved && Array.isArray(saved.open)){
  buttons[saved.view]?.click();
  for(const i of saved.open)if(foldList[i])foldList[i].open=true;
  for(const [i,left] of saved.left||[])if(scrollList[i])scrollList[i].scrollLeft=left;
  sync();
  // On a fresh page reached through the Classification link, the web font
  // can change row heights. Back/forward restores scroll in the browser.
  if(location.hash==='#resume')document.fonts.ready.then(()=>scrollTo(0,saved.y));
}
viewerLink();
window.addEventListener('pageshow',viewerLink);
