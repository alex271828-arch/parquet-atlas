// Only used by the split branch. A 3535 with even one forced leg of
// 566 has a metric subdivision into two 566 triangles. The diagonal
// may have zero equilibrium weight, so partial positive tests are off.
bool forcedSplit(){
  static const int leg=[](){
    for(int i=0;i<nt;i++)if(T[i].w=="566"){
      int value=match[i][0][0];
      assert(value>0 && value==match[i][0][2]);
      return value;
    }
    // When COUNT=0 the input has neither 566 nor 3535.
    assert(COUNT==0);
    return -1;
  }();
  for(int i=0;i<nd;i+=T[id[i]].m){
    if(tags[i]!=leg)continue;
    const auto &w=T[id[i]].w;
    if(w=="3535"||w=="5353")return true;
  }
  return false;
}
