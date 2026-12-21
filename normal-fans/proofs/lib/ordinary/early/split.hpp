// In triangle branches and the marked belt, a 3535 with a forced leg
// of 566 is drawn as two 566 triangles. Partial equilibrium tests
// permit zero on their shared base (see optional.hpp).
bool forcedSplit(){
  static const int leg=[](){
    for(int i=0;i<nt;i++)if(T[i].w=="566"){
      int value=match[i][0][0];
      assert(value>0 && value==match[i][0][2]);
      return value;
    }
    assert(false); // The complete input always includes 566.
    return -1;
  }();
  for(int i=0;i<nd;i+=T[id[i]].m){
    if(tags[i]!=leg)continue;
    const auto &w=T[id[i]].w;
    if(w=="3535"||w=="5353")return true;
  }
  return false;
}
