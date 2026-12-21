// Display metrics for the ordinary PP blocks. Feasibility comes from the
// assembly certificates. The numerical solve chooses one positive metric.
(() => {
  'use strict';
  const dot = (a, b) => {
    let c = 0;
    for (let i = a.length - 1; i >= 0; i--) c += a[i] * b[i];
    return c;
  };
  const add = (a, b, scale) => {
    for (let i = a.length - 1; i >= 0; i--) a[i] += scale * b[i];
  };
  const cross = (a, b) => [
    a[1] * b[2] - a[2] * b[1],
    a[2] * b[0] - a[0] * b[2],
    a[0] * b[1] - a[1] * b[0],
  ];

  // A straight passage through an unused fan node is still one primal
  // edge, so it contributes only once to the length objective.
  function contract(normals, edges, active) {
    const stars = normals.map(() => []);
    const id = new Int32Array(edges.length).fill(-1);
    for (const e of active) {
      const [a, b] = edges[e];
      stars[a].push(e);
      stars[b].push(e);
    }
    let count = 0;
    for (let i = 0; i < stars.length; i++) {
      if (stars[i].length < 3) continue;
      for (let e of stars[i]) {
        if (id[e] >= 0) continue;
        let v = i;
        for (;;) {
          id[e] = count;
          const [a, b] = edges[e];
          v = v === a ? b : a;
          if (stars[v].length !== 2) break;
          const [s, t] = stars[v];
          e = e === s ? t : s;
        }
        count++;
      }
    }
    return { stars, id, count };
  }

  // At a node the outgoing primal edge directions are the wall tangents
  // rotated through a right angle. Use only their relative turns. All
  // sector labels in the finite census are on the half-degree grid.
  function equations(normals, edges, { stars, id, count }) {
    const rows = [];
    const tick = Math.PI / 360;
    for (let v = 0; v < stars.length; v++) {
      const star = stars[v];
      if (star.length < 3) continue;
      const ray = e => cross(normals[v], normals[edges[e][0] === v ? edges[e][1] : edges[e][0]]);
      const x = ray(star[0]), y = cross(normals[v], x);
      const r = new Float64Array(count), s = new Float64Array(count);
      for (const e of star) {
        const p = ray(e);
        const angle = Math.round(Math.atan2(dot(p, y), dot(p, x)) / tick) * tick;
        r[id[e]] = Math.cos(angle);
        s[id[e]] = Math.sin(angle);
      }
      rows.push(r, s);
    }
    return rows;
  }

  // Complete pivoting keeps free-variable coefficients small. The final
  // columns form an orthonormal basis of the equilibrium space.
  function kernel(rows, n) {
    const order = Array.from({ length: n }, (_, i) => i);
    let rank = 0;
    for (; rank < rows.length && rank < n; rank++) {
      let pivot = 1e-10, pi = -1, pj = -1;
      for (let i = rank; i < rows.length; i++) {
        const row = rows[i];
        for (let j = rank; j < n; j++) {
          const a = Math.abs(row[j]);
          if (a > pivot) { pivot = a; pi = i; pj = j; }
        }
      }
      if (pi < 0) break;
      [rows[rank], rows[pi]] = [rows[pi], rows[rank]];
      [order[rank], order[pj]] = [order[pj], order[rank]];
      for (const row of rows) [row[rank], row[pj]] = [row[pj], row[rank]];
      const basis = rows[rank], f = 1 / basis[rank];
      for (let j = rank; j < n; j++) basis[j] *= f;
      for (let i = 0; i < rows.length; i++) {
        if (i === rank) continue;
        const row = rows[i], a = row[rank];
        if (Math.abs(a) > 1e-15) {
          for (let j = rank + 1; j < n; j++) row[j] -= a * basis[j];
        }
      }
    }
    const cols = [];
    for (let j = rank; j < n; j++) {
      const v = new Float64Array(n);
      v[order[j]] = 1;
      for (let i = 0; i < rank; i++) v[order[i]] = -rows[i][j];
      for (const u of cols) add(v, u, -dot(u, v));
      const scale = 1 / Math.sqrt(dot(v, v));
      for (let i = 0; i < n; i++) v[i] *= scale;
      cols.push(v);
    }
    return Array.from({ length: n }, (_, i) => Float64Array.from(cols, v => v[i]));
  }

  // Euclidean projection onto the halfspaces row.y >= 1. In the dual
  // active-set method a step either reaches a new bounding plane or drops
  // an old one whose multiplier has reached zero. Factor the active rows
  // by QR to avoid forming a poorly conditioned matrix of inner products.
  function nearestPositive(M) {
    const y = new Float64Array(M[0].length);
    for (const row of M) add(y, row, 1.55);
    const active = [], lambda = [], q = [], R = [];
    let candidate = null, weight = 0;
    for (let step = 0; step <= 20 * M.length + 100; step++) {
      if (!candidate) {
        let worst = 1 - 1e-9;
        for (const row of M) {
          const value = dot(y, row);
          if (value < worst) { worst = value; candidate = row; }
        }
        if (!candidate) return M.map(row => dot(y, row));
        weight = 0;
      }
      // Decompose the candidate into a normal to the active span and
      // a combination of active rows. Reuse the unaffected prefix of QR.
      const k = active.length;
      for (let i = q.length; i <= k; i++) {
        const v = (i === k ? candidate : active[i]).slice();
        const r = new Float64Array(i + 1);
        for (let j = 0; j < i; j++) {
          r[j] = dot(v, q[j]);
          add(v, q[j], -r[j]);
        }
        r[i] = Math.sqrt(dot(v, v));
        if (i < k) for (let j = 0; j < v.length; j++) v[j] /= r[i];
        q.push(v);
        R.push(r);
      }
      const v = q.pop(), r = R.pop(), norm = r[k];
      let t = norm > 1e-10 ? (1 - dot(y, candidate)) / (norm * norm) : Infinity;
      let drop = -1;
      for (let i = k - 1; i >= 0; i--) {
        r[i] /= R[i][i];
        for (let j = 0; j < i; j++) r[j] -= r[i] * R[i][j];
        if (r[i] > 1e-10 && lambda[i] / r[i] < t) {
          t = lambda[i] / r[i];
          drop = i;
        }
      }
      if (!Number.isFinite(t)) break;
      add(y, v, t);
      weight += t;
      for (let i = 0; i < k; i++) lambda[i] = Math.max(0, lambda[i] - t * r[i]);
      if (drop < 0) {
        active.push(candidate);
        lambda.push(weight);
        candidate = null;
      } else {
        active.splice(drop, 1);
        lambda.splice(drop, 1);
        q.length = R.length = drop;
      }
    }
    throw new Error('Could not construct a positive display metric.');
  }

  function solve(normals, edges, active) {
    const contracted = contract(normals, edges, active);
    const rows = equations(normals, edges, contracted);
    const unit = rows.every(row => Math.abs(row.reduce((a, b) => a + b, 0)) < 1e-10);
    const w = unit ? null : nearestPositive(kernel(rows, contracted.count));
    const lengths = new Float64Array(edges.length);
    for (const e of active) lengths[e] = unit ? 1 : w[contracted.id[e]];
    return lengths;
  }
  window.PPMetrics = Object.freeze({ solve });
})();
