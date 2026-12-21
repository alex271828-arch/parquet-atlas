// All edges in a sum from a completed node are already paired.
// Only the shared 66 base of two 566 triangles may carry zero weight.
bool required(int d){
  int j=O[d];
  assert(j>=0);
  return !(E[d]==key(6,6) && T[id[d]].m==3 && T[id[j]].m==3 &&
           fives[id[d]] && fives[id[j]]);
}
bool contradiction(int u,int v,int w){
  return (findeq(u)==findeq(v) && required(w)) ||
         (findeq(u)==findeq(w) && required(v));
}
