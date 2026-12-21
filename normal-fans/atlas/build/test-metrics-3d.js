// End-to-end 3D check of the shipped data. Run with node build/test-metrics-3d.js.
// No browser, server, Python dependencies or original research data are required.
'use strict';
const { inflateSync } = require('node:zlib');
const assert = require('node:assert/strict');
global.window = {};
require('../site/metrics.js');
require('../site/data/catalogue.js');
require('../site/data/hosts.js');
const parse = raw => JSON.parse(inflateSync(Buffer.from(raw, 'base64')));
const { routes, blocks } = parse(window.PPCatalogue);
const hosts = parse(window.PPHosts);
assert.equal(blocks.length-1,4958);
const counters = { fans: 0, placements: 0, generators: 0, unions: 0, exceptional: 0 };
let maxResidual = 0, minGap = Infinity;

// Exhaust all sets of up to five generators. On larger blocks, check every
// generator separately, the full union, and a few mixed selections.
function samples(gens, cap) {
  const masks = new Set(gens);
  masks.add(cap);
  if (gens.length <= 5) {
    for (const g of gens) for (const m of [...masks]) masks.add(m | g);
  } else {
    for (let k = 0; k < 3; k++) {
      let mixed = 0;
      for (let j = k; j < gens.length; j += 3) mixed |= gens[j];
      masks.add(mixed);
    }
  }
  return masks;
}

function verifyHost({ source, normals, edges, faces }, code) {
  counters.fans++;
  const n = edges.length + 2 - normals.length;
  const incident = Array.from({ length: n }, () => []);
  const rays = edges.map(([a, b, i, j], e) => {
    incident[i].push([e, j, 1]);
    incident[j].push([e, i, -1]);
    const [x, y, z] = normals[a], [u, v, w] = normals[b];
    const d = [y * w - z * v, z * u - x * w, x * v - y * u];
    const length = Math.hypot(...d);
    return d.map(t => t / length);
  });
  const q = [0];
  const walk = [];
  for (const i of q) {
    for (const [e, j, sign] of incident[i]) {
      if (q.includes(j)) continue;
      q.push(j);
      walk.push([i, j, e, sign]);
    }
  }
  assert.equal(q.length, n);
  const x = new Float64Array(n), y = x.slice(), z = x.slice();
  const ids = new Int32Array(n), face = new Int32Array(n);
  const live = new Uint8Array(edges.length);
  function root(i) {
    while (ids[i] !== i) i = ids[i] = ids[ids[i]];
    return i;
  }

  for (const { id, pos } of routes[source]) {
    const b = blocks[id];
    for (const p of pos) {
      counters.placements++;
      const coreNodes = new Set(p.base.flatMap(i=>edges[i].slice(0,2)));
      const generators = b.gen.filter(g => (g & p.cap) === g);
      const masks = samples(generators, p.cap);
      const extra = Object.entries(p.extra);
      for (const mask of masks) {
        const msg = code + ' block ' + id + ' mask ' + mask;
        const active = p.base.slice();
        for (const [key, packet] of extra) if (mask & (1 << +key)) active.push(...packet);
        let lengths;
        if (p.weights) {
          counters.exceptional++;
          lengths = new Float64Array(edges.length);
          p.weights.forEach((w, i) => { lengths[active[i]] = w; });
        } else {
          if (generators.includes(mask)) counters.generators++;
          else counters.unions++;
          lengths = window.PPMetrics.solve(normals, edges, active);
        }
        // Collapse the endpoints of omitted edges and compare the number
        // of distinct vertices against the inverse-operation counts.
        live.fill(0);
        for (const e of active) live[e] = 1;
        for (let i = 0; i < n; i++) ids[i] = i;
        let count = n;
        for (let e = 0; e < edges.length; e++) {
          if (live[e]) {
            assert(lengths[e] > 0 && Number.isFinite(lengths[e]), msg);
          } else {
            assert.equal(lengths[e], 0, msg);
            const u = root(edges[e][2]), v = root(edges[e][3]);
            if (u !== v) { ids[u] = v; count--; }
          }
        }
        // Euler's formula on the subdivided spherical graph includes the
        // degree-two nodes. This also counts a crossing centre only once.
        const addedNodes = new Set();
        for (let j=p.base.length;j<active.length;j++) {
          const [a,b]=edges[active[j]];
          if(!coreNodes.has(a))addedNodes.add(a);
          if(!coreNodes.has(b))addedNodes.add(b);
        }
        assert.equal(count, b.stats[0] + active.length - p.base.length - addedNodes.size, msg);
        // Integrate primal edge vectors on a spanning tree, then check all
        // transitions independently, including the zero-length ones.
        for (const [i, j, e, sign] of walk) {
          const w = sign * lengths[e], d = rays[e];
          x[j] = x[i] + w * d[0]; y[j] = y[i] + w * d[1]; z[j] = z[i] + w * d[2];
        }
        for (let e = 0; e < edges.length; e++) {
          const i = edges[e][2], j = edges[e][3], d = rays[e], w = lengths[e];
          const residual = Math.max(Math.abs(x[j] - x[i] - w * d[0]),
            Math.abs(y[j] - y[i] - w * d[1]), Math.abs(z[j] - z[i] - w * d[2]));
          maxResidual = Math.max(maxResidual, residual);
          assert(residual < 1e-8, msg + ' non-closing edge ' + e);
        }
        // For each fine node its exposed face must be exactly the incident
        // vertices after contraction. This includes edges and points.
        for (let i = 0; i < n; i++) ids[i] = root(i);
        face.fill(-1);
        for (let a = 0; a < normals.length; a++) {
          const [u, v, w] = normals[a];
          const k = faces[a][0];
          const h = u * x[k] + v * y[k] + w * z[k];
          for (const i of faces[a]) face[ids[i]] = a;
          for (let j = 0; j < n; j++) {
            if (ids[j] !== j) continue;
            const gap = h - (u * x[j] + v * y[j] + w * z[j]);
            if (face[j] === a) {
              assert(Math.abs(gap) < 1e-8, msg + ' non-coplanar face ' + a);
            } else {
              minGap = Math.min(minGap, gap);
              assert(gap > 1e-9, msg + ' incorrect support ' + a + ' at vertex ' + j);
            }
          }
        }
      }
    }
  }
}

for (const [code, host] of Object.entries(hosts)) verifyHost(host, code);
console.log({ ...counters, maxResidual, minGap });
assert.equal(counters.fans, 141);
assert.equal(counters.placements, 11141);
assert.equal(counters.generators, 122280);
assert.equal(counters.exceptional, 191);
assert.equal(new Set(Object.values(routes).flat().map(r=>r.id)).size,4958);
