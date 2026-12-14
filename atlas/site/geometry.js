/* Convex support-plane realization of the decorated truncated dodecahedron. */
(() => {
  const add = (a, b) => a.map((x, j) => x + b[j]);
  const sub = (a, b) => a.map((x, j) => x - b[j]);
  const mul = (a, t) => a.map(x => x * t);
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const cross = (a, b) => [a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]];
  const length = a => Math.hypot(...a);
  const average = points => mul(points.reduce(add, [0, 0, 0]), 1 / points.length);
  const edgeKey = (a, b) => a < b ? `${a}:${b}` : `${b}:${a}`;
  const phi = (1 + Math.sqrt(5)) / 2;

  function outwardRing(indices, vertices, normal) {
    const center = average(indices.map(i => vertices[i]));
    const u = sub(vertices[indices[0]], center);
    const v = cross(normal, u);
    const angle = i => {
      const q = sub(vertices[i], center);
      return Math.atan2(dot(q, v) / length(normal), dot(q, u));
    };
    return indices.slice().sort((a, b) => angle(a) - angle(b));
  }

  let cachedHost, frame;
  function hostFrame(host) {
    if (host === cachedHost) return frame;
    const normals = host.normals;
    const edges = new Map(host.edges.map(([a, b], i) => [edgeKey(a, b), i]));
    const corners = [];
    for (let a = 0; a < normals.length; a++) {
      for (let b = a + 1; b < normals.length; b++) {
        if (!edges.has(edgeKey(a, b))) continue;
        for (let c = b + 1; c < normals.length; c++) {
          if (!edges.has(edgeKey(a, c)) || !edges.has(edgeKey(b, c))) continue;
          const panels = [a, b, c];
          const ns = panels.map(i => normals[i]);
          const columns = ns.map((_, i) => cross(ns[(i+1)%3], ns[(i+2)%3]));
          const determinant = dot(ns[0], columns[0]);
          const inverse = columns.map(column => mul(column, 1 / determinant));
          const point = inverse.reduce(add, [0, 0, 0]);
          const oppositeEdges = panels.map((_, i) => edges.get(edgeKey(panels[(i+1)%3], panels[(i+2)%3])));
          corners.push({panels, inverse, point, oppositeEdges, normal: ns.reduce(add, [0, 0, 0])});
        }
      }
    }
    // The change in the missing panel's affine deficit across one original edge.
    const first = corners[0];
    const next = corners.find(q => first.panels.filter(i => q.panels.includes(i)).length === 2);
    const missing = first.panels.find(i => !next.panels.includes(i));
    frame = {corners, span: 1 - dot(normals[missing], next.point)};
    cachedHost = host;
    return frame;
  }

  function shell(host, recipe, collapsed) {
    const {normals, edges} = host, {corners, span} = hostFrame(host);
    const planes = normals.map((n, panel) => ({n, h: 1, face: {kind: collapsed.has(panel) ? 'collapse' : 'panel', panel}}));
    let vertices;
    if (recipe.bare) {
      vertices = corners.map(corner => corner.point);
    } else {
      // At zero collapses the truncation gives the regular truncated dodecahedron.
      // At twelve it gives the uniform rhombicosidodecahedron. Each depth is
      // measured in affine panel deficits X_i = 1 - n_i·x, independently of units.
      const fraction = collapsed.size / normals.length;
      const epsilon = span * ((1-fraction) / (2*(2+phi)) + fraction / 6);
      const bevels = new Set(recipe.S);
      const depth = edges.map(([i, j], edge) => {
        const count = Number(collapsed.has(i)) + Number(collapsed.has(j));
        const b = count ? count * epsilon : bevels.has(edge) ? 2*epsilon/3 : 0;
        if (b) planes.push({n: add(normals[i], normals[j]), h: 2-b, face: {kind: 'bevel', edge}});
        return b;
      });
      const unique = new Map();
      // On the truncation facet at an old vertex, X_i+X_j+X_k=t. At the
      // end of a bevel of depth b the three deficits are (t-b,b,0), up to order.
      for (const {panels, normal, inverse, point, oppositeEdges} of corners) {
        const count = panels.filter(i => collapsed.has(i)).length;
        const t = epsilon * (1 + Math.max(1, count));
        planes.push({n: normal, h: 3-t, face: {kind: 'vertex'}});
        for (let i = 0; i < 3; i++) {
          const b = depth[oppositeEdges[i]];
          const alongEdge = sub(point, mul(inverse[i], t-b));
          for (const j of [(i+1)%3, (i+2)%3]) {
            const p = sub(alongEdge, mul(inverse[j], b));
            unique.set(p.map(x => Math.round(x * 1e9)).join(','), p);
          }
        }
      }
      vertices = [...unique.values()];
    }
    const faces = planes.map(({n, h, face}) => {
      const ids = [];
      vertices.forEach((p, i) => { if (Math.abs(h - dot(n, p)) < 1e-8) ids.push(i); });
      return {...face, v: outwardRing(ids, vertices, n)};
    });
    return {vertices, faces};
  }

  // Reverse the original cupola to its decagonal base, preserving the rim.
  function centerDisk(baseFace, faces) {
    const top = new Set(baseFace.v);
    const disk = new Set(faces.filter(f => f.v.some(v => top.has(v))));
    const rim = new Map();
    for (const face of disk) {
      face.v.forEach((a, i) => {
        const b = face.v[(i+1)%face.v.length], key = edgeKey(a, b);
        if (rim.has(key)) rim.delete(key);
        else rim.set(key, [a, b]);
      });
    }
    return {disk, rim: [...new Set([...rim.values()].flat())]};
  }

  function addCupola(vertices, faces, ring, normal, panel, kind, cut) {
    // ring[0]--ring[1] borders a triangle. The alternating basal lengths
    // may differ. Each triangular wall is equilateral, each other wall rectangular.
    const center = average(ring.map(i => vertices[i]));
    const a = length(sub(vertices[ring[1]], vertices[ring[0]]));
    const b = length(sub(vertices[ring[2]], vertices[ring[1]]));
    const rays = Array.from({length: 5}, (_, i) => sub(mul(add(vertices[ring[2*i]], vertices[ring[2*i+1]]), .5), center));
    const apothem = length(rays[0]);
    const radius = b / (2 * Math.sin(Math.PI/5));
    const height = Math.sqrt(3*a*a/4 - (apothem-radius)**2);
    const apexes = rays.map(ray => add(add(center, mul(normal, height)), mul(ray, radius/apothem)));
    const insert = p => vertices.push(p) - 1;
    const crown = cut ? ring.map((v, j) => insert(mul(add(vertices[v], apexes[Math.floor(j/2)]), .5))) : apexes.map(insert);
    for (let i = 0; i < 5; i++) {
      const j = 2*i, k = (j+2)%10;
      const triangle = cut ? [ring[j], ring[j+1], crown[j+1], crown[j]] : [ring[j], ring[j+1], crown[i]];
      const rectangle = [ring[j+1], ring[k], cut ? crown[k] : crown[(i+1)%5], cut ? crown[j+1] : crown[i]];
      faces.push({v: triangle, kind, panel}, {v: rectangle, kind, panel});
    }
    faces.push({v: crown, kind, panel});
  }

  globalThis.buildSolid = recipe => {
    const host = globalThis.host;
    const collapsed = new Set(recipe.D);
    const {vertices, faces} = shell(host, recipe, collapsed);
    if (recipe.bare || !(recipe.U.length || recipe.M.length)) return {vertices, faces};
    const panels = new Map(faces.filter(f => 'panel' in f).map(f => [f.panel, f]));
    const cut = new Set(recipe.T);
    const omit = new Set(), additions = [];
    function decorate(panel, kind, phase) {
      const face = panels.get(panel), normal = host.normals[panel];
      let ring = face.v, removed = new Set([face]);
      if (kind === 'center') {
        const {disk, rim} = centerDisk(face, faces);
        ring = outwardRing(rim, vertices, normal);
        removed = disk;
      }
      for (const f of removed) omit.add(f);
      if (phase === 0) {
        additions.push({v: ring, kind, panel});
        return;
      }
      // Ordinary triangles face an original panel. After gyration they face
      // a neighboring collapsed pentagon. The other five rim edges border walls.
      const firstIsTriangle = faces.some(f => !removed.has(f) && (f.kind === 'panel' || f.kind === 'collapse') &&
        f.v.includes(ring[0]) && f.v.includes(ring[1]));
      if (!firstIsTriangle) ring = [...ring.slice(1), ring[0]];
      addCupola(vertices, additions, ring, normal, panel, kind, phase === 2);
    }
    recipe.U.forEach(panel => decorate(panel, 'seat', cut.has(panel) ? 2 : 1));
    recipe.M.forEach((panel, i) => decorate(panel, 'center', recipe.phases[i]));
    const result = [...faces.filter(f => !omit.has(f)), ...additions];
    // Diminution removes the old pentagonal crown's five vertices.
    const used = new Set(result.flatMap(f => f.v));
    const remap = new Map([...used].map((v, i) => [v, i]));
    return {vertices: [...used].map(i => vertices[i]), faces: result.map(f => ({...f, v: f.v.map(i => remap.get(i))}))};
  };
})();
