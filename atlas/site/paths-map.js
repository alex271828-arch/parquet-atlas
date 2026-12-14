// The longer path comes first. U is a restorable isolated pentagon.
const PathMap=(()=>{
  'use strict';
  const shapes={8:'4-vertex path',9:'Single edge',10:'Disjoint edges',11:'3-vertex path',12:'5-vertex path',13:'Path + edge'};
  function component(t,i){
    if(t.labels[i]==='U')return 'Other pentagons';
    return t.shape===10&&i>=2||t.shape===13&&i>=3?'Separate edge':'Path';
  }
  const positions={
    ABCD:[[56,143],[212,57],[368,143],[524,57]],
    AB:[[165,100],[415,100]],
    ABU:[[78,100],[283,100],[506,100]],
    ABC:[[86,144],[290,56],[494,144]],
    ABCU:[[54,144],[198,56],[342,144],[526,100]],
    ABCDE:[[50,144],[170,56],[290,144],[410,56],[530,144]],
    double:[[55,144],[205,56],[375,144],[525,56]],
    separate:[[46,144],[152,56],[258,144],[408,144],[534,56]]
  };
  const glyphs={8:[[11,21],[28,7],[45,21],[62,7]],9:[[24,14],[49,14]],
      10:[[6,20],[23,8],[49,20],[66,8]],11:[[16,20],[36,7],[56,20]],
      12:[[5,20],[20,7],[36,20],[52,7],[67,20]],13:[[5,20],[18,7],[31,20],[53,20],[67,7]]};
  return ContactPatterns.create({shapes,component,glyphs,graphBox:'0 0 580 200',
    primary:'Path',extension:'Separate edge',front:2,
    positions:t=>positions[t.shape===10?'double':t.shape===13?'separate':t.labels]});
})();
