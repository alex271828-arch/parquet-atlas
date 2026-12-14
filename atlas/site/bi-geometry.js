// Uncut icosahedral vertices are fivefold tips. Bevel a matching of their
// edges using the same local split and normal bisector as on the rotundas.
const BiGeometry = (() => {
  'use strict';
  const edges=IcoData.edges.map(word=>Array.from(word,c=>IcoData.labels.indexOf(c)));
  const ends=site=>edges[site];

  function surface(core,mask) {
    const {faces,opened,tips,n,vertices}=IcoGeometry.surface(core,mask);
    // Even with every contact closed the bevels change the old metric.
    // Use its incidence and normals only, and solve for all lengths again.
    if (vertices) for (const face of faces) delete face.angles;
    const model={faces,opened,tips,n:n??vertices.length};
    const sites=core.bevels.map(word=>IcoData.edges.indexOf(word));
    return BrGeometry.bevel(model,sites,ends);
  }

  function build(core,mask) {
    const shape=surface(core,mask);
    return {...RotGeometry.realize(shape),splitTips:shape.splitTips};
  }
  return {surface,build,ends};
})();
