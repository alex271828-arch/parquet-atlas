// Run with node research/parquet_triangles_explorer_check.js [data directory].
const check=require('./parquet_contact_explorer_check');
const assert=require('node:assert/strict');
const shapes=[
  [14,5,5,22,112,1,'AB BC AC AD'],
  [15,1,1,10,46,113,'AB BC AC AD BE'],
  [16,1,1,3,44,159,'AB BC AC AD DE'],
  [17,3,3,3,16,203,'AB BC AC']
];
const centers={};
function checkState({W,diagram,s,faces,slots}){
  const {t,tips,open,n}=s;
  // The first three contacts enclose the central triangular face. Splitting
  // a corner replaces one 60-degree angle by two 120-degree angles. Each
  // restored ABC tip merges one such pair on the side of its pentagon.
  const center=t.faces.findIndex(([v])=>t.points.slice(0,3).every(i=>v.includes(i)));
  assert(center>=0);
  assert.equal(t.center,center);
  assert.equal(t.faces[center][1].join(''),'333');
  const f=faces.find(g=>g.templateFace===center);
  assert.equal(diagram.category(f.angles,f.node,t,center),'Central face');
  assert.equal(faces.filter(g=>diagram.category(g.angles,g.node,t,g.templateFace)==='Central face').length,1);
  const r=W.count((open|~slots)&7)-W.count(tips&7);
  assert.equal(f.v.length,3+r);
  assert.equal(f.angles.filter(k=>k===6).length,2*r);
  assert.equal(f.angles.filter(k=>k===3).length,3-r);
  if(s===W.types[n])centers[f.v.length]=(centers[f.v.length]||0)+1;
}
// Derived by lifting the 38 register cores to their templates and enumerating
// opening supports before taking orbits. One coupled pair is also mandatory.
check({
  family:'triangles',map:'TriangleMap',shapes,checkState,
  expected:{
    placements:46,states:276,fullOnly:0,edits:1742,proposals:564,restricted:118,
    forcedOpen:24,forcedClosed:0,faceCount:5209,
    openCores:3,closedCores:0,pairedCores:3,
    sectors:{B:202,C6:14,Z:2}
  }
});
assert.deepEqual(centers,{3:23,4:86,5:82,6:27});
