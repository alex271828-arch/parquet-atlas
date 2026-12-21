// Browser regression tests on the standalone distribution. Requires Playwright.
const {chromium}=require('playwright');
const path=require('node:path');
const {pathToFileURL}=require('node:url');
const assert=require('node:assert/strict');
const url=process.argv[2]||pathToFileURL(path.resolve(__dirname,'../site/index.html')).href;
(async()=>{
  const browser=await chromium.launch({executablePath:process.env.CHROME_PATH||undefined,headless:true});
  let p;
  try {
    p=await browser.newPage({viewport:{width:1320,height:825}});
    const errors=[];
    p.on('pageerror',e=>errors.push(e.message));
    p.on('console',e=>{if(e.type()==='error')errors.push(e.text())});
    p.setDefaultTimeout(8500);
    await p.goto(url);
    const waitID=async id=>p.waitForFunction(id=>document.querySelector('#typeID').textContent==='PP '+id.toLocaleString('en-US'),id);
    const click=id=>p.click('#'+id);
    const browseView=name=>p.click('#fanDialog [data-view="'+name+'"]');
    const group=i=>p.click('#fanDialog [data-group="'+i+'"]');
    const pickFan=i=>p.click('#fanDialog [data-pick="'+i+'"]');
    const listed=()=>p.locator('#fanList .fanCard').evaluateAll(els=>els.map(e=>e.dataset.host).sort());
    const read=id=>p.locator('#'+id).innerText();
    const text=async (id,want)=>assert.equal(await read(id),want);
    const checkHash=want=>assert.equal(new URL(p.url()).hash,want);
    const checkCoreTerms=async selector=>{
      assert.doesNotMatch(await p.innerText(selector),/\b(?:blocks?|B\d+|exceptional)\b/i);
    };
    const button=mask=>p.locator('#gens button[data-g="'+mask+'"]');
    const jump=async id=>{
      await click('find');await p.fill('#ppInput',String(id));await p.press('#ppInput','Enter');
      await waitID(id);
    };
    // Reference values come from matching canonical angular maps to the
    // previous Atlas independently of this edition's route/ID conversion.
    const base=url.split('#')[0];
    const expectType=async (id,v,e,f,atlas,suffix)=>{
      await waitID(id);
      await text('ppStats',v+' vertices · '+e+' edges · '+f+' faces');
      await text('fanStats',v+' chambers · '+e+' walls · '+f+' nodes');
      await text('atlas','Atlas '+atlas);
      const href=await p.getAttribute('#atlas','href');
      assert.equal(href,'https://alex271828-arch.github.io/parquet-polyhedra/'+suffix);
      assert(await p.isVisible('#solid') && await p.isVisible('#sphere'));
    };
    const direct=async (id,core)=>{
      await p.goto(base+'#PP'+id);await waitID(id);
      await p.waitForFunction(()=>location.hash.startsWith('#M'));
      await text('headline','Core '+core);
      assert.match(new URL(p.url()).hash,new RegExp('^#M[0-9]{3}/C'+core+'/[0-9]+/assembly/'));
    };
    // Look for a placement supporting every site on the specified maximum.
    const full=async (id,core,fan,selection='0')=>{
      const info=await p.evaluate(async({id,fan})=>{
        const {route:{block:b}}=await Assembly.locate(id);
        const h=b.hosts.find(h=>h.code===fan);
        if(!h) throw Error('No '+fan+' for C'+b.core);
        const r=h.routes.find(r=>r.id===b.id);
        return {id:b.id,core:b.core,kind:b.kinds,pos:r.pos.findIndex(p=>p.cap===Assembly.union(b.gen))+1};
      },{id,fan});
      assert.equal(info.id,core);assert.equal(info.core,core);assert(info.pos>0,'Incomplete route '+fan+'/C'+core);
      await p.goto(base+'#'+fan+'/C'+core+'/'+info.pos+'/assembly/'+selection);
      await waitID(id);await text('headline','Core '+core);
      return info.kind;
    };
    const unionValue=async v=>assert.equal(await p.inputValue('#unions'),String(v));
    await expectType(686277,30,54,26,'10.1495','paths.html#type-1495');
    const initial=p.url();
    assert.equal(await p.locator('#siteKey button').count(),3);
    await click('siteDetails');
    await text('siteTitle','Core 958 · M022');
    assert.equal(await p.locator('#siteLegend .sketch').count(),3);
    assert.match(await read('siteSummary'),/32 PP types/);
    await p.click('#legacy summary');
    const oldRows=p.locator('#legacyRows button');
    assert.equal(await oldRows.count(),8);
    assert.match(await p.locator('#legacyRows [aria-current=true]').innerText(),/Old C4653 · B2738/);
    await oldRows.first().click();await waitID(185311);
    await click('siteDetails');await p.click('#legacy summary');
    assert.match(await p.locator('#legacyRows [aria-current=true]').innerText(),/Old C2242 · B1135/);
    await oldRows.last().click();await waitID(686277);
    checkHash('#M022/C958/1/assembly/1.2.4');
    assert.equal(await button(1).getAttribute('aria-pressed'),'true');
    assert.equal(await button(4).getAttribute('aria-pressed'),'true');
    assert.equal(await button(2).getAttribute('aria-pressed'),'true');
    await button(2).click();await expectType(686269,28,51,25,'10.1491','paths.html#type-1491');
    checkHash('#M022/C958/1/assembly/1.4');
    // One axis, a shared wall between pentagons and an ordinary opening.
    await button(8).click();
    await expectType(686270,29,52,25,'10.1493','paths.html#type-1493');
    await unionValue(13);
    const composed=p.url();
    await click('clear');await waitID(185311);
    await button(8).click();await waitID(185313);
    await button(4).click();await waitID(686266);
    await button(1).click();await waitID(686270);
    assert.equal(p.url(),composed,'Reversing three operations preserves the precise assembly');
    await p.reload();await waitID(686270);await unionValue(13);
    await click('all');await expectType(686280,32,56,26,'10.1498','paths.html#type-1498');
    // The two axes crossing in one square produce a new four-way node.
    await p.selectOption('#unions','3');
    await expectType(185323,28,51,25,'8.3832','one-diamond.html#type-3832');
    await p.selectOption('#unions','1');
    await expectType(185315,26,48,24,'8.3703','one-diamond.html#type-3703');
    await p.selectOption('#unions','4');
    await expectType(686265,27,50,25,'10.1483','paths.html#type-1483');
    await p.selectOption('#unions','0');
    await expectType(185311,25,47,24,'8.3640','one-diamond.html#type-3640');
    const ids958=[185311,185315,185319,185323,686265,686269,686273,686277,
      185313,185317,185321,185325,686266,686270,686274,686278,
      185312,185316,185320,185324,686267,686271,686275,686279,
      185314,185318,185322,185326,686268,686272,686276,686280];
    await p.evaluate(async ids=>{
      const {route:{block:b}}=await Assembly.locate(ids[0]);
      if(b.id!==958||b.types!==32||b.kinds.join()!=='axis,axis,pair,open,open')throw Error('Wrong merged class');
      if(b.original.join()!=='2242,2243,2244,2245,4650,4651,4652,4653')throw Error('Old core numbering mismatch');
      for (let m=0;m<ids.length;m++){
        const id=await Assembly.identify(b,m);
        if(id!==ids[m]) throw Error('Incorrect type at C958/'+m);
        const {route,i,chosen}=await Assembly.locate(id);
        if(route.block!==b||Assembly.union(chosen)!==m||!Assembly.fits(m,route.pos[i].cap))throw Error('Reverse route '+id);
      }
    },ids958);
    const checkSites=async (core,fan,kind,empty,first,second,joined)=>{
      const kinds=await full(empty,core,fan);
      assert(kinds.every(x=>x===kind) && kinds.length>=2);
      await button(1).click();await expectType(...first);
      await button(2).click();await expectType(...joined);await unionValue(3);
      const link=p.url();
      await click('clear');await waitID(empty);
      await button(2).click();await waitID(second);
      await button(1).click();await waitID(joined[0]);
      assert.equal(p.url(),link,'Order of '+kind+' sites changes the route');
    };
    await checkSites(1446,'M035','cap3',269230,[269231,10,18,10,'9.1420','no-contacts.html#type-1420'],
      269231,[28778809,12,21,11,'9.1419','no-contacts.html#type-1419']);
    await checkSites(4531,'M121','bevel8',18488854,[18488856,30,51,23,'9.1667','no-contacts.html#type-1667'],
      18488856,[18488858,32,54,24,'9.1666','no-contacts.html#type-1666']);
    await checkSites(4554,'M132','bevel',23610682,[23610683,81,139,60,'1.17495727','#0-1-4086979'],
      23610684,[23610685,83,142,61,'1.17495733','#0-1-4086985']);
    await checkSites(426,'M011','pair',34072,[34073,22,49,29,'10.1128','paths.html#type-1128'],
      34073,[260197,24,52,30,'9.2217','no-contacts.html#type-2217']);
    assert.deepEqual(await full(731760,2505,'M135'),['cap5','cap5','cap5']);
    await button(1).click();await expectType(731761,27,50,25,'9.1955','no-contacts.html#type-1955');
    await click('all');await expectType(40659216,35,60,27,'9.1946','no-contacts.html#type-1946');
    await unionValue(7);
    assert.deepEqual(await full(739665,2763,'M035'),Array(6).fill('open4'));
    assert.equal(await p.locator('#gens button[data-g="1"]').count(),0,'Only admissible generators may be selected');
    await button(7).click();await waitID(742662);
    await button(9).click();await expectType(742669,16,28,14,'9.810','no-contacts.html#type-810');
    await unionValue(15); // Overlapping generators share site zero.
    await button(7).click();await waitID(739670);
    await button(7).click();await waitID(742669);await unionValue(15);
    await click('all');await expectType(17548617,18,30,14,'9.800','no-contacts.html#type-800');
    // Each remaining mixture of old and new operations has a known full result.
    for(const [core,fan,empty,kinds,id,v,e,f,atlas,suffix] of [
      [22,'M037',29,'axis,pair',28778815,18,31,15,'9.1998','no-contacts.html#type-1998'],
      [2519,'M043',731796,'axis,open',28778774,38,63,27,'8.3812','one-diamond.html#type-3812'],
      [3313,'M092',8710135,'open,pair',8711190,42,72,32,'4.741833','beveled.html#type-741833'],
      [3539,'M032',15724771,'axis,open4',28778827,24,39,17,'9.704','no-contacts.html#type-704']
    ]){
      assert.equal([...new Set(await full(empty,core,fan))].sort().join(),kinds);
      await click('all');await expectType(id,v,e,f,atlas,suffix);
      await direct(id,core);await expectType(id,v,e,f,atlas,suffix);
    }
    // This merged family cannot use its bare core.
    await full(24,19,'M037','2');await click('clear');
    await text('typeID','No PP type');assert(!await p.isVisible('#solid'));
    await button(18).click();await waitID(34256);
    await button(20).click();await unionValue(22);
    await click('all');await expectType(18241479,18,31,15,'9.1999','no-contacts.html#type-1999');
    await direct(56,37);
    const oldExample=base+'#M131/C37/1/assembly/3.6';
    await p.goto(oldExample);await waitID(56);
    assert(await p.isVisible('#onlyFree'),'M131 optional-wall filter is visible without opening filters');
    const n131='2,036';await text('nCores',n131);
    await p.check('#onlyFree');await text('nCores','1,751 of 2,036');
    await p.uncheck('#onlyFree');await text('nCores',n131);
    assert((await p.getAttribute('#atlas','href')).endsWith('icosahedron.html#type-48'));
    await p.goto(initial);await waitID(686277);

    // Test every featured route at its advertised maximum. The last two
    // cases rely on the large catalogue's compressed PP address index.
    const featured=[
      [958,686277],[486,739513],[1446,269231],[4,535],[426,34073],[4653,28102274],
      [4422,18405356],[2763,739670],[37,56],[1518,269553],[4774,40659479],[4701,29436856]
    ];
    for(const [core,id] of featured){
      await click('operations');
      assert.equal(await p.locator('#exampleGrid button').count(),featured.length);
      await p.locator('#exampleGrid button').filter({hasText:new RegExp(' · C'+core+'(?![0-9])')}).click();
      await waitID(id);await text('headline','Core '+core);
      assert(await p.isVisible('#siteKey button:first-of-type'));
    }
    await p.goto(initial);await waitID(686277);

    // Browse by operation across the entire catalogue, independently of the current fan.
    await click('operations');await click('opDirectory');
    await text('opCount','4,958 cores · 41,544 nonempty generators · 53,319,718 PP types');
    await p.selectOption('#opSort','gen');
    const directoryRows=p.locator('#opResults button');
    assert.equal(await directoryRows.first().getAttribute('data-id'),'3441');
    await click('opNext');await text('opPage','31–60 of 4,958');await click('opBack');
    await text('opPage','1–30 of 4,958');
    for(const [kind,count] of Object.entries({fixed:850,expandable:4108,mixed:698,axis:181,open:3696,
        bevel:173,open4:71,bevel8:14,pair:711,cap3:3,cap5:9})){
      await p.selectOption('#opKind',kind);
      const tally=(await p.locator('#opCount').textContent()).split(' ')[0];
      assert.equal(tally,count.toLocaleString('en-US'));
    }
    await directoryRows.first().click();await waitID(731761);
    await text('headline','Core 2505');await unionValue(1);
    await p.goto(initial);await waitID(686277);

    // Exploring a family or following its cross-links leaves the active assembly intact.
    await click('browse');
    assert.equal(await p.locator('#fanDialog [data-group]:visible').count(),9);
    await group(3);await pickFan(132);
    await p.click('#fanDialog [data-family="0"]');
    assert(await p.isVisible('#fanDialog [data-pick="132"]'));
    assert(await p.isVisible('#fanDialog [data-family="3"]'));
    await p.selectOption('#fanSubgroup','21');
    await pickFan(15);await pickFan(21);
    await p.selectOption('#fanSubgroup','-1');await pickFan(132);
    await browseView('symmetry');
    assert.equal(await p.locator('#fanDialog [data-group]:visible').count(),5);
    await group(4);
    for(const i of [12,17,29,38,114,118,125,130]){
      assert(await p.isVisible('#fanDialog [data-pick="'+i+'"]'),'Missing rotational fan '+i);
    }
    await browseView('all');await p.check('#onlyInd');
    assert.deepEqual(await listed(),['M004','M005','M006','M008','M009','M010','M011',
      'M012','M029','M119','M120','M131','M140','M141']);
    await p.uncheck('#onlyInd');
    assert.equal((await listed()).length,141);
    await p.fill('#fanSearch','M132');
    await p.click('.fanEntry .fanFamilyLink');
    await text('fanSelected','M132');
    await p.click('#fanLinks [data-symmetry="2"]');
    await text('fanSelected','M132');await text('fanGroup','Lune');
    await p.keyboard.press('Escape');
    assert.equal(p.url(),initial);await text('typeID','PP 686,277');

    // Compare two placements on the same sphere, then enter the selected fan.
    await click('host');await browseView('dominoes');
    assert.equal(await p.locator('#fanRoot option').count(),10);
    await p.selectOption('#fanRoot','40');await pickFan(31);
    await p.selectOption('#fanRoot','43');await pickFan(23);
    const preview=()=>p.locator('#fanPreview').evaluate(canvas=>new Promise(resolve=>
      requestAnimationFrame(()=>requestAnimationFrame(()=>resolve(canvas.toDataURL())))));
    const central=await preview();
    await pickFan(22);assert.notEqual(await preview(),central);
    // M098 and the default representative of M088 are related by a
    // symmetry. Moving forward and back should preserve the camera and walls.
    await p.selectOption('#fanRoot','107');await pickFan(98);
    const initial98=await preview();
    await p.press('#fanPreview','ArrowRight');
    const rotated98=await preview();assert.notEqual(rotated98,initial98);
    await p.click('[data-move="88"]');await text('fanSelected','M088');
    await p.click('[data-move="98"]');assert.equal(await preview(),rotated98);
    await click('resetFan');assert.equal(await preview(),initial98);
    await p.selectOption('#fanRoot','43');await pickFan(22);
    await click('openFan');await p.waitForSelector('#fanDialog',{state:'hidden'});
    assert.match(new URL(p.url()).hash,/^#M022\/C\d+\/\d+\/max\//);
    assert.match(await read('hostName'),/^M022/);
    await p.goto(oldExample);await waitID(56);
    const lookup=async (text,id,family='0',cell='')=>{
      await click('find');await p.selectOption('#numbering',family);
      if(cell) await p.selectOption('#atlasCell',cell);
      await p.fill('#ppInput',text);await p.press('#ppInput','Enter');
      await p.waitForSelector('#jump',{state:'hidden'});await waitID(id);
    };
    const lookupCore=async (query,core)=>{
      await click('find');await p.fill('#ppInput',query);await p.press('#ppInput','Enter');
      await p.waitForSelector('#jump',{state:'hidden'});await text('headline','Core '+core);
    };
    await lookupCore('C958',958);
    await lookupCore('old B47',37);await waitID(53);
    await lookupCore('old C4653',958);await waitID(686277);
    await lookup('10.1491',686269);await text('headline','Core 958');
    await lookup('9.1955',731761);await text('headline','Core 2505');
    await lookup('11.1',733347);
    await text('headline','Core 2570');await text('atlas','Atlas 11.1');
    assert.deepEqual(await p.locator('#gens button').allTextContents(),['∅','{1}','{0, 2}','{3}']);
    assert.equal(await button(0).getAttribute('aria-pressed'),'true');
    await text('ppStats','24 vertices · 45 edges · 23 faces');
    await lookup('1',19527866,'1','0-1');
    await lookup('29,626',23640488,'2','rectangles0-0');
    await lookup('1',733347,'11');
    await lookup('Atlas 11.10',733378);
    await lookup('https://alex271828-arch.github.io/parquet-polyhedra/triangles.html#type-1',733347);
    await click('find');await p.fill('#ppInput','11.219');await p.press('#ppInput','Enter');
    await p.getByText('For Triangles and their extensions, enter a type from 1 to 218.').waitFor();
    await p.keyboard.press('Escape');
    await lookup('PP #56',56);
    await p.goto(oldExample);
    await p.waitForSelector('#gens button[data-g="6"][aria-pressed=true]');
    await button(6).click();await waitID(54);
    await button(12).click();await waitID(57);
    await click('clear');await waitID(53);
    await button(9).click();await button(6).click();await waitID(57);
    await p.selectOption('#unions','7');await waitID(56);
    await p.click('[data-stage=max]');await waitID(49632365);
    await text('ppStats','120 vertices · 180 edges · 62 faces');
    await p.click('[data-stage=core]');await waitID(53);
    await click('omitted');
    await p.click('[data-stage=assembly]');await waitID(56);
    await click('omitted');
    const before=await p.evaluate(()=>[sphere.toDataURL(),solid.toDataURL()]);
    await p.locator('#sphere').press('ArrowRight');
    await p.waitForTimeout(80);
    const after=await p.evaluate(()=>[sphere.toDataURL(),solid.toDataURL()]);
    assert.notEqual(before[0],after[0]);assert.notEqual(before[1],after[1]);
    await click('reset');await click('flip');await click('minus');await click('plus');
    await click('expand');await p.keyboard.press('Escape');
    assert.equal(await p.getAttribute('#expand','aria-pressed'),'false');
    await p.fill('#searchCore','1520');await p.press('#searchCore','Enter');await text('headline','Core 1520');
    await p.click('[data-stage=core]');await text('typeID','No PP type');
    assert(!await p.isVisible('#solid')&&!await p.isVisible('#atlas'));
    await click('firstOpen');await waitID(269558);
    await jump(40659480);await text('ppStats','64 vertices · 96 edges · 34 faces');
    await text('otherHosts','Available on 5 fans');
    await click('otherHosts');await p.click('.fanCard:not([aria-current=true])');await waitID(40659480);
    assert(await p.isVisible('#placements'));
    await p.selectOption('#placements','1');
    await click('all');
    await click('editSites');await p.fill('#siteInput','99');await p.press('#siteInput','Enter');
    assert((await p.innerText('#custom .error')).length>0);
    await p.keyboard.press('Escape');
    await click('host');await p.fill('#fanSearch','M107');await p.click('[data-host="M107"]');
    await p.fill('#searchCore','3441');await p.press('#searchCore','Enter');
    assert.equal(await p.locator('#gens button').count(),777);
    await click('all');await p.waitForSelector('#atlas:visible');
    const large=await read('typeID');
    assert(p.url().endsWith('/all'));await p.reload();await p.waitForSelector('#atlas:visible');
    assert.equal(large,await read('typeID'));
    await click('clear');
    await button(await p.locator('#gens button').first().getAttribute('data-g')).click();
    await click('onlyPicked');assert.equal(await p.locator('#gens button').count(),1);
    await p.click('[data-stage=max]');assert(!await p.isChecked('#onlyPicked'));
    await click('host');await browseView('all');await p.selectOption('#family','Shortened');
    assert.equal(await p.locator('.fanCard').count(),2);
    await p.click('[data-host="M141"]');await waitID(53319682);
    await direct(53319718,4958);
    await jump(53319718);await text('ppStats','22 vertices · 33 edges · 13 faces');
    await text('headline','Core 4958');await text('tag','Fixed');
    await direct(53319564,4804);await text('tag','Fixed');
    await p.goto(base+'#M136/C4804/1/assembly/0');await waitID(53319564);
    checkHash('#M136/C4804/1/assembly/0');
    await click('filters');await p.selectOption('#mode',{label:'Fixed'});
    await text('nCores','25 of 29');
    assert(await p.locator('#coreList').getByText('Core 4804',{exact:true}).isVisible());
    await checkCoreTerms('#coreList');
    await click('unfilter');
    await p.fill('#searchCore','4804');await p.press('#searchCore','Enter');await waitID(53319564);
    await text('headline','Core 4804');await text('tag','Fixed');
    await click('guide');await p.waitForSelector('#help:visible');
    await p.keyboard.press('Escape');
    await jump(1);await jump(56);
    await click('host');await browseView('all');await p.click('.fanCard[data-host="M012"]');await waitID(5772);
    assert.equal(await p.locator('#gens button').count(),1);
    assert.equal((await p.locator('#gens button').innerText()).trim(),'∅');
    assert(await p.isVisible('#browseChoices'));
    await click('browseChoices');
    assert(await p.isVisible('#fanDialog')&&await p.isChecked('#hasChoices'));
    assert.equal(await p.locator('.fanCard').count(),131);
    await p.uncheck('#hasChoices');
    assert.equal(await p.locator('.fanCard').count(),141);
    await p.keyboard.press('Escape');
    await p.goto(oldExample);await waitID(56);
    assert(await p.isVisible('#onlyFree'));
    await p.goto('about:blank');
    await p.setViewportSize({width:388,height:662});
    for(const [link,id,c] of [[url,686277,958],[oldExample,56,37]]) {
      await p.goto(link);await waitID(id);
      await text('headline','Core '+c);
      const buttons=p.locator('#gens button');
      assert.equal(await buttons.count(),6);
      assert(await buttons.evaluateAll(els=>scrollY===0&&els.every(el=>{
        const r=el.getBoundingClientRect(), box=el.parentElement.getBoundingClientRect();
        return r.width>0&&r.height>0&&getComputedStyle(el).visibility==='visible'&&
          r.top>=Math.max(0,box.top)&&r.bottom<=Math.min(innerHeight,box.bottom)&&
          r.left>=Math.max(0,box.left)&&r.right<=Math.min(innerWidth,box.right);
      })),'All six C'+c+' generators fit at 388 × 662 without scrolling');
    }
    await p.setViewportSize({width:390,height:844});
    await click('mCore');await p.fill('#searchCore','31');await p.press('#searchCore','Enter');
    await waitID(43);await text('headline','Core 31');
    await p.selectOption('#unions','2');await waitID(43);
    await click('mHost');await p.fill('#fanSearch','snub');await p.click('[data-host="M012"]');await waitID(5772);
    await click('guide');await p.click('#examples button:first-child');await waitID(686277);
    await click('theme');
    // Exercise the fan picker at phone width in the alternate theme.
    await p.setViewportSize({width:320,height:700});
    for(const [button,dialog]of [['operations','operationDialog'],['siteDetails','siteDialog']]){
      await click(button);
      assert(await p.locator('#'+dialog).evaluate(el=>el.open && el.scrollWidth<=el.clientWidth+1 &&
        el.getBoundingClientRect().width<=innerWidth),dialog+' fits at 320px');
      await p.keyboard.press('Escape');
    }
    await click('operations');await click('opDirectory');
    for(const id of ['opViews','opDirectory','opResults','operationDialog']){
      assert(await p.locator('#'+id).evaluate(el=>el.scrollWidth<=el.clientWidth+1),id+' fits on a phone');
    }
    await p.keyboard.press('Escape');
    await click('mHost');
    const fitsDialog=()=>p.locator('#fanDialog').evaluate(el=>
      el.scrollWidth<=el.clientWidth+1 && el.getBoundingClientRect().width<=innerWidth);
    await browseView('families');assert(await fitsDialog(),'Family grid fits on a phone');
    await group(0);assert(await fitsDialog(),'Necklace controls fit on a phone');
    await browseView('dominoes');await p.selectOption('#fanRoot','43');await pickFan(22);
    assert(await fitsDialog(),'Domino preview fits on a phone');
    await browseView('all');assert(await fitsDialog(),'Fan filters fit on a phone');
    await p.keyboard.press('Escape');await waitID(686277);
    for(const width of [320,360,430,650,799,959,1010,1400]) {
      await p.setViewportSize({width,height:800});await p.waitForTimeout(65);
      assert(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),'overflow at '+width);
    }
    await click('host');await browseView('all');
    assert.equal(await p.locator('.fanCard').count(),141);
    await p.keyboard.press('Escape');
    assert.deepEqual(errors,[]);
    console.log('Passed browser tests for all eight site kinds, mixed operations, commutativity, old PP numbers and Atlas links, family and symmetry views, domino placements, indecomposables, linked views, fixed and expandable cores, generator filters, 777-generator core, shared placements, shortened fans, PP and Atlas searches, reload, widths 320–1400 and mobile controls.');
  }catch(e){
    if(p) console.error('Failed at',p.url(),await p.locator('#typeID').textContent({timeout:1000}).catch(()=>''),await p.locator('#toast').textContent({timeout:1000}).catch(()=>''));
    throw e;
  }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
