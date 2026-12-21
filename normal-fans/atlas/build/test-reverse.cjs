// Exercise the shipped scripts and data with Node.js 20+, without a browser.
// Run from the atlas directory with node build/test-reverse.cjs.
'use strict';
const assert = require('node:assert/strict');
global.window = globalThis;
for (const script of ['data/hosts', 'data/catalogue', 'data/addresses', 'data/links', 'assembly', 'links']) {
  require('../site/' + script + '.js');
}

async function main() {
  const db = await Assembly.load();
  const blocks = db.legacy.slice(1);
  assert.equal(db.blocks.length-1,4958);
  assert.equal(blocks.length, 7696);
  assert.equal(db.total, 53319718);
  // The global operation catalogue must offer every site on the selected
  // maximal fan. Every filter must have a generator that restores its site.
  for(const b of db.blocks.slice(1)){
    const all=(1<<b.kinds.length)-1;
    assert.equal(Assembly.union(b.gen),all);
    assert(b.hosts.some(h=>h.routes.find(r=>r.id===b.id).pos.some(p=>p.cap===all)));
  }
  const counts=Object.values(db.hosts).map(h=>{
    const maxima=h.routes.map(r=>Math.max(...r.pos.map(p=>Assembly.generators(r.block,p).filter(Boolean).length)));
    assert.equal(maxima.filter(Boolean).length,h.expandable);
    return Math.max(...maxima);
  });
  assert.equal(counts.filter(n=>n>=1).length,131);
  assert.equal(counts.filter(n=>n>=2).length,125);
  for (const [link,family,ordinal] of [
    ['./#0-1-1-119',1,13408749],['./#bare',1,22965305],
    ['rotundas.html#rectangles0-0-29626-ab',2,17390636],
    ['rotundas.html#antiprism-2-22',2,17463561],
    ['icosahedron.html#type-48--a',3,48],['beveled-cuts.html#type-3-AB-2-3',5,3],
    ['triangles.html?faces=abc.0#type-10-1-2',11,10]
  ]) assert.deepEqual(atlasParseURL(link),{family,ordinal});
  assert.throws(()=>atlasParseURL('./#0-1-8176049'));
  assert.throws(()=>atlasParseURL('infinite.html#type-1'));
  await assert.rejects(atlasLookup(db,11,219));
  const families = new Set();
  let checks = 0;

  async function roundTrip(block, offset, expected) {
    const id = block.start + offset;
    const page = await Assembly.masks(block, Math.floor(offset / db.step));
    const mask = page[offset % db.step];
    const {host,route,i,chosen} = await Assembly.locate(id);
    assert(chosen && route.block.legacy.includes(block.id));
    const selection = Assembly.union(chosen);
    assert(Assembly.fits(selection,route.pos[i].cap));
    assert.equal(await Assembly.identify(route.block,selection),id);
    const ref = atlasLink(route.block,selection,id);
    const context = 'PP ' + id + ', block ' + block.id + ', mask ' + mask + ', ' + ref.url;
    assert.equal(ref.exact, true, context);
    const parsed = atlasParseURL(ref.url);
    assert(parsed, context);
    const {family, ordinal} = parsed;
    assert(Number.isInteger(family) && family >= 1 && family <= 13, context);
    assert(Number.isInteger(ordinal) && ordinal > 0, context);
    assert.equal(ref.label, 'Atlas ' + family + '.' + ordinal, context);
    if (expected) assert.deepEqual(parsed, expected, context);
    assert.equal(await atlasLookup(db, family, ordinal), id, context);
    families.add(family);
    checks++;
  }

  // Independent references catch the two directions sharing the same mistake.
  for (const [family, ordinal, id] of [
    [11, 1, 733347], [3, 48, 56], [1, 8972888, 49632365], [12, 52, 53319718],
  ]) {
    assert.equal(await atlasLookup(db, family, ordinal), id, 'Atlas ' + family + '.' + ordinal);
    const block = blocks.find(b => b.start <= id && id < b.start + b.types);
    await roundTrip(block, id - block.start, {family, ordinal});
  }

  // Test both endpoints and an interior address wherever one exists. Cross
  // the first compressed page boundary and vary the suffix on large blocks.
  for (const block of blocks) {
    const n = block.types;
    const offsets = new Set([0, Math.floor(n / 2), n - 1]);
    if (n > db.step) {
      offsets.add(db.step - 1);
      offsets.add(db.step);
      offsets.add((block.id * 104729) % n);
    }
    if (n > 1000000) {
      for (let i = 1; i < 17; i++) offsets.add(Math.floor(n * i / 17));
    }
    for (const offset of offsets) await roundTrip(block, offset);
  }
  assert.equal(families.size, 13);

  // These two families restart URL numbering in every cell. Test both sides
  // of each boundary, including the distinct #bare address.
  for (const [index, cells] of PPLinks.cells.entries()) {
    const family = index + 1;
    for (const [, first, size] of cells) {
      for (const ordinal of new Set([first, first + size - 1])) {
        const id = await atlasLookup(db, family, ordinal);
        const block = blocks.find(b => b.start <= id && id < b.start + b.types);
        assert(block, 'Atlas ' + family + '.' + ordinal);
        await roundTrip(block, id - block.start, {family, ordinal});
      }
    }
  }
  // Every PP in a merged interval, including noncontiguous old addresses.
  let translated=0;
  for(const old of blocks) {
    const b=Assembly.fromAddress(old.id,0).block;
    if(!b.new) continue;
    for(let i=0;i<Math.ceil(old.types/db.step);i++) {
      const page=await Assembly.masks(old,i);
      for(let k=0;k<page.length;k++) {
        const {mask}=Assembly.fromAddress(old.id,page[k]);
        const mapped=Assembly.address(b,mask);
        assert.equal(mapped.block,old);
        assert.equal(mapped.mask,page[k]);
        assert.equal(await Assembly.identify(b,mask),old.start+i*db.step+k);
        translated++;
      }
    }
  }
  assert.equal(translated,3012814);
  console.log('Verified',translated,'PP addresses reassigned to merged cores.');
  console.log('Passed', checks, 'Atlas round trips in', blocks.length, 'address intervals,',db.blocks.length-1,'cores and', families.size, 'families.');
}

main().catch(error => { console.error(error); process.exitCode = 1; });
