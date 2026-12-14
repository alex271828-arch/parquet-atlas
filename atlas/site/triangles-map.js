// ABC is the contact triangle. Gold pentagons are the leaves or the tail.
const TriangleMap=(()=>{
  'use strict';
  const shapes={14:'One leaf',15:'Two leaves',16:'Two-edge tail',17:'Triangle alone'};
  const positions={
    14:[[260,235],[490,235],[375,51],[90,87]],
    15:[[190,235],[390,235],[290,51],[48,100],[532,100]],
    16:[[321,235],[530,235],[426,51],[184,94],[50,235]],
    17:[[175,235],[405,235],[290,51]]
  };
  const glyphs={
    14:[[30,23],[54,23],[42,5],[12,7]],
    15:[[25,23],[47,23],[36,5],[6,7],[66,7]],
    16:[[43,23],[66,23],[55,5],[24,7],[6,23]],
    17:[[24,23],[48,23],[36,5]]
  };
  const primary='ABC pentagons',extension='Extension';
  return ContactPatterns.create({shapes,glyphs,positions:t=>positions[t.shape],
    component:(t,i)=>i<3?primary:extension,primary,extension,
    graphBox:'0 0 580 286',front:3,showLinks:true,centerColor:'#7ba4ed'});
})();
