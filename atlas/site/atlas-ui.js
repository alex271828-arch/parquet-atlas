const AtlasUI = (() => {
  'use strict';
  const $ = id => document.getElementById(id);
  const icons = {
    gallery:'M3 3h7v7H3zM14 3h7v7h-7zM3 14h7v7H3zM14 14h7v7h-7z',
    down:'m6 9 6 6 6-6',
    book:'M12 6Q8 3 2 5v14q6-2 10 1 4-3 10-1V5q-6-2-10 1v14',
    link:'m10 14 4-4M9 7l2-2a5.65 5.65 0 0 1 8 8l-2 2m-2 2-2 2a5.65 5.65 0 0 1-8-8l2-2',
    cube:'M12 2 21 7v10l-9 5-9-5V7ZM3 7l9 5 9-5m-9 5v10',
    dodec:'M12 2 20 6l2 9-6 6H8l-6-6 2-9ZM12 2v5l6 4 4 4M4 6l2 5 6-4M2 15l4-4 2 6v4m0-4h8v4m0-4 2-6 2-5',
    map:'M3 8a2.5 2.5 0 1 0 5 0 2.5 2.5 0 1 0-5 0M14 5a2.5 2.5 0 1 0 5 0 2.5 2.5 0 1 0-5 0M11 18a3 3 0 1 0 6 0 3 3 0 1 0-6 0M8 7l6-1.5m2 2-1.5 7.5m-7.5-5 5 6',
    label:'M3 4v7.2L13 21l8-8L11.3 3H4ZM7.5 7.5h.5v.5h-.5z',
    expand:'M4 9V4h5m6 0h5v5m0 6v5h-5m-6 0H4v-5',
    contract:'M9 4v5H4m11-5v5h5M4 15h5v5m11-5h-5v5',
    plus:'M5 12h14M12 5v14',minus:'M5 12h14',close:'M6 6l12 12M6 18 18 6',
    turn:'M14 4a8 8 0 1 1-8.8 3M3 4h6v6M4 9l5-5',
    reset:'M4 4v6h6M4 10A8 8 0 1 1 6 18',
    home:'M3 10 12 3 21 10M5 9v11h5v-6h4v6h5V9',
    left:'m15 6-6 6 6 6',right:'m9 6 6 6-6 6',
    shuffle:'M3 6h2c6 0 8 12 14 12h2m-3-3 3 3-3 3M3 18h2c2 0 3.6-1.6 5-3.6m4-5C15.5 7.4 17 6 19 6h2m-3-3 3 3-3 3',
    drag:'M12 2v20m-3-17 3-3 3 3M9 19l3 3 3-3M2 12h20M5 9l-3 3 3 3m14-6 3 3-3 3',
    data:'M9 3C5 3 6 7 6 9s-1 3-3 3c2 0 3 1 3 3s-1 6 3 6m6-18c4 0 3 4 3 6s1 3 3 3c-2 0-3 1-3 3s1 6-3 6',
    download:'M12 3v12m-5-5 5 5 5-5M4 16v5h16v-5'
  };
  function icon(id) {
    return '<svg class="icon" viewBox="0 0 24 24" stroke="currentColor" stroke-width="1.75" stroke-linecap="round" stroke-linejoin="round" fill="none" aria-hidden="true"><path d="'+icons[id]+'"/></svg>';
  }
  document.querySelectorAll('[data-icon]').forEach(i => i.innerHTML = icon(i.dataset.icon));

  const num = n => n.toLocaleString('en-US');
  const sum = values => values.reduce((a,b)=>a+b,0);
  let statusTimer;
  function announce(message,undo) {
    $('status').textContent = message;
    if (undo) {
      const button=document.createElement('button');
      button.textContent='Undo';
      button.onclick=()=>{ $('status').hidden=true; undo(); };
      $('status').append(button);
    }
    $('status').hidden = false;
    clearTimeout(statusTimer);
    statusTimer = setTimeout(()=>$('status').hidden=true,undo?6500:2600);
  }
  const plur = (value,word) => value+' '+word+(value===1?'':'s');
  function setNumber(input,value,total,change) {
    input.type = 'text';
    input.inputMode = 'numeric';
    input.autocomplete = 'off';
    input.value = num(value);
    input.onfocus = () => {input.value=String(value);input.select();};
    const submit = () => {
      const raw = input.value.replace(/[,\s]/g,'');
      const next = Number(raw);
      if (!/^\d+$/.test(raw) || next<1 || next>total) {
        announce('Enter a number from 1 to '+num(total)+'.');
        input.value = num(value);
      } else if (next!==value) change(next);
      else input.value=num(value);
    };
    input.onkeydown = e => {
      if (e.key==='Escape') {input.value=String(value);input.blur();}
      if (e.key==='Enter') {e.preventDefault(); input.blur();}
    };
    input.onblur = submit;
  }
  function field(symbol,label) {
    const row = document.createElement('div');
    row.className = 'field';
    row.innerHTML = '<span class="caption"><span class="letter">'+symbol+'</span>'+label+'</span><div class="choices"></div>';
    $('selectors').append(row);
    return row.lastElementChild;
  }
  function chooser(parent,title,options,current,change,compact=false) {
    if (options.length===1 && !compact) {
      const text = document.createElement('span');
      text.className = 'empty-choice';
      text.textContent = options[0].title;
      parent.append(text);
      return;
    }
    const wrap = document.createElement('div'), input = document.createElement('select');
    wrap.className = 'select'+(compact?' compact':'');
    input.setAttribute('aria-label',title);
    for (const opt of options) input.add(new Option(opt.title,opt.value));
    input.value = String(current);
    input.title = input.selectedOptions[0].text;
    input.onchange = () => {
      input.title = input.selectedOptions[0].text;
      change(input.value);
      document.querySelector('select[aria-label="'+title+'"]')?.focus({preventScroll:true});
    };
    wrap.append(input);
    parent.append(wrap);
  }
  function expand() {
    const full = $('workspace').classList.toggle('expanded');
    $('expand').innerHTML = icon(full?'contract':'expand');
    $('expand').title = full?'Exit expanded view':'Expand viewer';
    $('expand').setAttribute('aria-label',$('expand').title);
    $('chooser').inert = full;
    document.querySelector('header').inert = full;
  }
  $('expand').onclick = expand;
  document.addEventListener('keydown',e=>{
    if (e.key==='Escape' && !$('dialog').open && $('workspace').classList.contains('expanded')) expand();
  });
  function modal(title,html) {
    $('dialog').removeAttribute('data-mode');
    $('dialog-title').textContent = title;
    $('content').innerHTML = html;
    $('dialog').showModal();
    $('dialog').scrollTop = 0;
  }
  $('guide').onclick = () => modal('Using the atlas',
    '<h3>Filter the Atlas by face</h3><p>Open <b>Faces</b> to set each angle word to <b>In</b> (at least one), <b>Out</b> (none) or <b>Any</b>. All the conditions must hold together. Only whole faces count, regardless of the Tiles setting.</p>'+
    (FaceFilter.family===14?'': '<p><b>Type</b> keeps the original number '+(FaceFilter.family<=2?'within the selected cell':'in the family')+
    '. <b>Match</b> gives the position among all matching types in this family. Use either number to jump. Reset opens the first match. Copy link includes the face conditions.</p>')+
    $('help').innerHTML);
  $('close').onclick = () => $('dialog').close();
  $('dialog').onclick = e => {
    const b = $('dialog').getBoundingClientRect();
    if (e.clientX<b.left || e.clientX>b.right || e.clientY<b.top || e.clientY>b.bottom) $('dialog').close();
  };
  $('copy').onclick = async () => {
    try {
      await navigator.clipboard.writeText(location.href);
      announce('Link copied');
    } catch {
      modal('Link to this type','<input id="address" style="width:100%" readonly>');
      $('address').value = location.href;
      $('address').select();
    }
  };
  // The category tab and construction Reset always share the same first
  // entry. An explicit type link can also restore its saved labelling.
  function bindNavigation(openFirst,openLink) {
    if (FaceFilter.active) return FaceFilter.bind(openLink,openFirst);
    function reset() {
      $('status').hidden=true;
      if ($('tiles').getAttribute('aria-pressed')==='true') View.switchTo(false);
      openFirst();
      View.reset();
    }
    function navigate() {
      const hash=location.hash;
      if (hash && openLink(hash)) return;
      reset();
      if (hash) announce('Unknown type. Showing Type 1.');
    }
    $('reset').title ||= 'Return to Type 1 in this category';
    $('reset').onclick=reset;
    window.addEventListener('hashchange',navigate);
    navigate();
  }
  return {$, icon, num, sum, announce, plur, setNumber, field, chooser, modal, bindNavigation};
})();

// A model opened from the classification has a route back to its exact table.
(() => {
  const link=document.querySelector('.atlas-index');
  if(!link)return;
  if(document.referrer && new URL(document.referrer).origin===location.origin &&
    /\/classification(?:\.html)?\/?$/.test(new URL(document.referrer).pathname))link.hash='resume';
  const save=()=>{try{sessionStorage.setItem('parquet.viewer',JSON.stringify(location.href));}catch{}};
  link.addEventListener('click',save);
  link.addEventListener('auxclick',save);
})();
