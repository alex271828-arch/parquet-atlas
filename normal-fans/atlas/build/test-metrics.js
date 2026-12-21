// Check the support, positivity and equilibrium using the unrounded 3D vectors.
'use strict';
global.window = {};
require('../site/metrics.js');
const input = require('node:readline').createInterface({ input: process.stdin });
const assert = require('node:assert/strict');
let host, edges, normals, directions, done = false, cases = 0;
let worstResidual = 0, largestRatio = 0;
input.on('line', line => {
  const item = JSON.parse(line);
  if (item === 'complete') {
    done = true;
    return;
  }
  if (!Array.isArray(item)) {
    ({ host, edges, normals } = item);
    directions = edges.map(([i, j]) => {
      const [a, b, c] = normals[i], [u, v, w] = normals[j];
      const r = [b * w - c * v, c * u - a * w, a * v - b * u];
      const length = Math.hypot(...r);
      return r.map(x => x / length);
    });
    return;
  }
  const [block, mask, active] = item;
  const message = host + ' block ' + block + ' mask ' + mask;
  const lengths = window.PPMetrics.solve(normals, edges, active);
  const sum = normals.map(() => [0, 0, 0]);
  let lo = Infinity, hi = 0;
  for (let k = 0, slot = 0; k < edges.length; k++) {
    if (active[slot] !== k) {
      assert.equal(lengths[k], 0, message);
      continue;
    }
    slot++;
    assert(lengths[k] > 0 && Number.isFinite(lengths[k]), message);
    lo = Math.min(lo, lengths[k]);
    hi = Math.max(hi, lengths[k]);
    const [u, v] = edges[k];
    for (let j = 0; j < 3; j++) {
      const x = directions[k][j] * lengths[k];
      sum[u][j] += x;
      sum[v][j] -= x;
    }
  }
  const residual = Math.max(...sum.map(v => Math.hypot(...v)));
  assert(residual < 1e-8, message + ' residual ' + residual);
  largestRatio = Math.max(largestRatio, hi / lo);
  worstResidual = Math.max(worstResidual, residual);
  cases++;
});
input.on('close', () => {
  assert(done && cases > 0);
  console.log({ cases, worstResidual, largestRatio });
});
