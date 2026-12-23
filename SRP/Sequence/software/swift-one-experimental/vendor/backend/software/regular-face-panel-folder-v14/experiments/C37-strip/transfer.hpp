// A prefix sum on a conservative raster in the two fold cosines.
// Value zero marks absence in the necessary source strip cover.
#include "strip_maps.hpp"
constexpr int GSIZE=512;
int prefix_count[GSIZE+1][GSIZE+1]{};
bool use_transfer=false;
bool read_grid(const char* filename) {
 std::ifstream input(filename,std::ios::binary);
 if (!input)return false;
 for(int i=0;i<GSIZE;i++) {
  for(int j=0;j<GSIZE;j++) {
   int val=input.get();
   if (val!=0 && val!=1)return false;
   prefix_count[i+1][j+1]=prefix_count[i][j+1]+prefix_count[i+1][j]-prefix_count[i][j]+val;
  }
 }
 if(input.peek()!=std::char_traits<char>::eof())return false;
 use_transfer=true;return true;
}
bool forbidden_transfer(I first,I second) {
 if(!use_transfer||!finite(first)||!finite(second))return false;
 I a=(C(1)+first)*C(GSIZE/2),b=(C(1)+second)*C(GSIZE/2);
 if(!finite(a)||!finite(b))return false;
 auto idx=[](double x){return int(std::clamp(x,0.,double(GSIZE-1)));};
 int x=idx(a.l),X=idx(a.u)+1,y=idx(b.l),Y=idx(b.u)+1;
 return prefix_count[X][Y]-prefix_count[x][Y]-prefix_count[X][y]+prefix_count[x][y]==0;
}
