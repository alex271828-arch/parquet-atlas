// Run with node research/parquet_paths_explorer_check.js [data directory].
const check=require('./parquet_contact_explorer_check');
const shapes=[
  [8,61,68,250,819,1,'AB BC CD'],
  [9,89,176,273,376,820,'AB'],
  [10,31,55,113,230,1196,'AB CD'],
  [11,14,20,29,77,1426,'AB BC'],
  [12,1,1,7,40,1503,'AB BC CD DE'],
  [13,6,12,12,24,1543,'AB BC DE']
];
check({
  family:'paths',map:'PathMap',shapes,
  expected:{
    placements:744,states:1750,fullOnly:85,edits:6143,proposals:1467,restricted:201,
    forcedOpen:42,forcedClosed:60,faceCount:37147,
    openCores:20,closedCores:18,pairedCores:21,
    sectors:{B:1269,Z:224,C10:27,C6:39,C5:5,A:1,C4:1}
  }
});
