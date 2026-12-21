#include "hull.hpp"
// On wide quadrilateral sides use only the monotone comparison bounds.
// Otherwise take a tightest pivot. On a pentagon choose a tightest pair.
bool reduceLink(Face &t,I *v) {
 int m=t.m;
 if(!compareBounds(t,v))return false;
 if(m==5&&!boxes::bound(int(&t-T),v))return false;
 int best=0;
 Int w=5*unit;
 for(int i=0;i<m;i++){
   Int r=v[i].u-v[i].l;
   if(m==5)r+=v[(i+1)%5].u-v[(i+1)%5].l;
   if(r<w){w=r;best=i;}
 }
 if(m==4 && w>unit/512) return true;
 dy::Star h{t.w,{}};
 for(int a=0;a<m;a++){
    int b=(a+best)%m;
    h.w[a]=t.w[(b+1)%m];
    h.a[a]=A(v[b]);
    if(!h.a[a].tighten())return false;
 }
 if(!dy::solve(h))return false;
 for(int a=0;a<m;a++)v[(a+best)%m]=h.a[a].c;
 return true;
}
