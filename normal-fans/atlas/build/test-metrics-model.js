// Test the browser's own geometry, highlighting map and placement selection.
// Node.js 20+. Run with node build/test-metrics-model.js
'use strict';
const assert = require('node:assert/strict');
global.window = globalThis;
for (const script of ['data/hosts', 'data/catalogue', 'data/addresses', 'assembly', 'metrics', 'model']) {
  require('../site/' + script + '.js');
}
const { dot, cross, diff, unit } = Geometry;
const stats = { fans: 0, generators: 0, unions: 0, bare: 0, crossings: 0, maxResidual: 0, minGap: Infinity };
const kinds = new Set();

function checkSites(h,p,b,model,msg) {
  const old=h.normals.map(()=>[]);
  for (const e of p.base) {
    const [a,c]=h.edges[e];
    old[a].push(c);
    old[c].push(a);
  }
  const hubs=new Map();
  for (const [k,detail] of Object.entries(model.details)) {
    const kind=b.kinds[k];
    kinds.add(kind);
    assert.equal(detail.ports.length,kind==='cap3'?3:kind==='cap5'?5:2,msg);
    for (const [a,c] of detail.ports) {
      // The highlighted sector is exactly the 120 degree sector split
      // into two 60 degree sectors by the packet's terminal ray.
      const ray=v=>unit(cross(h.normals[a],h.normals[v]));
      const angles=old[a].map(v=>dot(ray(c),ray(v))).sort((x,y)=>y-x);
      assert(Math.abs(angles[0]-.5)<1e-7 && Math.abs(angles[1]-.5)<1e-7,msg+' sector');
    }
    assert(Math.abs(dot(model.centers[k],model.centers[k])-1)<1e-8,msg+' label');
    if(kind==='axis')for (const i of detail.inner) {
      if(hubs.has(i)) {
        const other=hubs.get(i);
        assert(dot(model.centers[other],model.centers[k])<.9999,msg+' axis labels');
      }
      hubs.set(i,k);
    }
  }
}

function expectedStats(b,model,msg) {
  let [v,e,f]=b.stats;
  const axes=new Set();
  for(const k of Assembly.bits(model.m)) {
    const kind=b.kinds[k];
    if(kind==='cap5'){v+=4;e+=5;f++;}
    else if(['bevel','bevel8','pair','cap3'].includes(kind)) {v+=2;e+=3;f++;}
    else {
      assert(['open','open4','axis'].includes(kind),msg+' unknown site '+kind);
      v++;e++;
      if(kind==='axis')for(const i of model.details[k].inner) {
        if(axes.has(i)) {v++;e+=2;f++;stats.crossings++;}
        axes.add(i);
      }
    }
  }
  assert.equal(model.facets.filter(t=>t.restored!==0).length, f-b.stats[2],msg+' new faces');
  return [v,e,f];
}
function checkShape(h, p, model, expected, msg) {
  const { stats: [nv,ne,nf], id, lines, facets, active, keep, sites, degree, link, xyz } = model;
  assert.equal(nv, expected[0], msg);
  assert.equal(ne, expected[1], msg);
  assert.equal(nf, expected[2], msg);
  assert.equal(active.length, keep.size, msg);
  assert.equal(lines.size, ne, msg);
  assert.equal(facets.length, nf, msg);
  const faces = new Int16Array(nv).fill(-1);
  let nArcs = 0;
  for (const line of lines.values()) {
    const {u, v, nodes, arcs, key, site} = line;
    assert(u !== v && nodes.length === 2 && nodes[0] !== nodes[1], msg);
    for (const e of arcs) {
      const [a,b,i,j] = h.edges[e];
      assert.equal(link[e], key, msg);
      assert.equal(site, sites[e], msg);
      assert((id[i] === u && id[j] === v) || (id[j] === u && id[i] === v), msg);
      if (degree[a] > 2) assert(nodes.includes(a), msg);
      if (degree[b] > 2) assert(nodes.includes(b), msg);
      nArcs++;
      if (xyz) {
        const d = diff(xyz[id[j]], xyz[id[i]]);
        const t = cross(h.normals[a], h.normals[b]);
        assert(dot(d, t) > 1e-10, msg + ' edge orientation');
        assert(Math.max(Math.abs(dot(h.normals[a],d)), Math.abs(dot(h.normals[b],d))) < 1e-8, msg);
      }
    }
  }
  assert.equal(nArcs, active.length, msg);
  if (!xyz) return;
  assert(model.error < 1e-8 && xyz.length === nv, msg);
  stats.maxResidual = Math.max(stats.maxResidual, model.error);
  for (const { i, vs } of facets) {
    const normal = h.normals[i];
    const d = dot(normal, xyz[vs[0]]);
    assert(d > 0 && vs.length === degree[i], msg);
    for (const v of vs) faces[v] = i;
    for (let v = 0; v < nv; v++) {
      const gap = d - dot(normal, xyz[v]);
      if (faces[v] === i) assert(Math.abs(gap) < 1e-8, msg);
      else {
        assert(gap > 1e-9, msg);
        stats.minGap = Math.min(stats.minGap, gap);
      }
    }
  }
}
async function main() {
  const db = await Assembly.load();
  assert.equal(db.blocks.length-1,4958);
  for (const h of Object.values(db.hosts)) {
    stats.fans++;
    const [top, pos, identifier] = h.top;
    const r = h.routes.find(r=>r.id === top);
    assert.equal(await Assembly.identify(r.block, r.pos[pos].cap), identifier, h.code);
    const full = Geometry.make(h, r.pos[pos], r.pos[pos].cap, true);
    checkShape(h, r.pos[pos], full, h.stats, h.code);
    const topSet = new Set(h.active);
    assert(full.active.length === topSet.size && full.active.every(i => topSet.has(i)), h.code);
    for (const r of h.routes) {
      const b = r.block;
      for (const p of r.pos) {
        const gens = Assembly.generators(b,p);
        const masks = new Set(gens);
        masks.add(p.cap);
        masks.add(0);
        if (gens.length >= 3) masks.add(gens[1] | gens[gens.length - 1]);
        for (const m of masks) {
          const msg = h.code + ' block ' + b.id + ' mask ' + m;
          const valid = !!m || gens.includes(0);
          const result = Geometry.make(h,p,m,valid);
          if (m===p.cap) checkSites(h,p,b,result,msg);
          const expected=expectedStats(b,result,msg);
          checkShape(h,p,result,expected,msg);
          if (!valid) stats.bare++;
          else if (gens.includes(m)) stats.generators++;
          else stats.unions++;
        }
      }
    }
  }
  assert.equal(stats.fans,141);
  assert(stats.crossings>0);
  assert.deepEqual([...kinds].sort(),['axis','bevel','bevel8','cap3','cap5','open','open4','pair']);
  console.log(stats);
}
main().catch(e => { console.error(e); process.exitCode=1; });
