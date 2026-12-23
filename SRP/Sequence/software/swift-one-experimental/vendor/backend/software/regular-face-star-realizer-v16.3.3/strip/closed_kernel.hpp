// Try four-face certificates only on narrow parameter boxes. This affects cost only.
bool try_kernel_quartets=false;
template<class T> struct KernelPlane {array<T,3> n; T b;};
template<class T> static T kernel_det(const array<T,3>& a,const array<T,3>& b,const array<T,3>& c){
 return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0]);
}
// A strict positive dependence of four normals eliminates the orientation
// whose nonpositive face inequalities would have a strictly positive sum.
template<class T> static int kernel_orientation(const vector<KernelPlane<T>>& faces,const array<int,4>& q){
 const auto& a=faces[q[0]];const auto& b=faces[q[1]];
 const auto& c=faces[q[2]];const auto& d=faces[q[3]];
 T w0=kernel_det(b.n,c.n,d.n);int s=strict_sign(w0);if(!s)return 0;
 T w1=-kernel_det(a.n,c.n,d.n);if(strict_sign(w1)!=s)return 0;
 T w2=kernel_det(a.n,b.n,d.n);if(strict_sign(w2)!=s)return 0;
 T w3=-kernel_det(a.n,b.n,c.n);if(strict_sign(w3)!=s)return 0;
 int sum=s*strict_sign(w0*a.b+w1*b.b+w2*c.b+w3*d.b);
 return sum<0?1:sum>0?2:0;
}
array<array<int,4>,2> recent_quartets{};
int quartet_exclusions(const vector<KernelPlane<I>>& planes){
 int n=int(planes.size()),excluded=0;
 vector<KernelPlane<double>> hints;
 auto mid=[](I x){return (x.l+x.u)*.5;};
 for(const auto& plane:planes)hints.push_back({{mid(plane.n[0]),mid(plane.n[1]),mid(plane.n[2])},mid(plane.b)});
 auto consider=[&](array<int,4> q){
  if(q[0]>=q[1]||q[3]>=n)return;
  int hint=kernel_orientation(hints,q);if(!hint||(hint&excluded))return;
  int proof=kernel_orientation(planes,q);
  if(bad){bad=false;return;} // overflow only skips this optional witness
  if(proof){recent_quartets[proof-1]=q;excluded|=proof;}
 };
 // A previously successful quartet is only a scheduling hint. Its planes and
 // every strict interval sign are checked again for this cell and orientation.
 for(auto q:recent_quartets)consider(q);
 for(int i=0;i<n && excluded!=3;++i)for(int j=i+1;j<n && excluded!=3;++j)
  for(int k=j+1;k<n && excluded!=3;++k)for(int l=k+1;l<n && excluded!=3;++l)consider({i,j,k,l});
 return excluded;
}
// The body and its center lie within 64 unit edges of chart origin P[9].
// Test both possible global orientations. Missing faces and uncertain signs
// cannot exclude a placement. Only strict impossibility of closed halfspaces
// can exclude one orientation.
bool closed_kernel_impossible(){
 static const int triples[][3]={FACE_TRIPLES};
 vector<KernelPlane<I>> planes;
 for(const auto &f:triples){
  if(!has(f[0])||!has(f[1])||!has(f[2]))continue;
  array<I,3> a,b,c;
  for(int i=0;i<3;++i){
   a[i]=I(P[f[0]][i]);b[i]=I(P[f[1]][i])-a[i];c[i]=I(P[f[2]][i])-a[i];
  }
  array<I,3> n={b[1]*c[2]-b[2]*c[1],b[2]*c[0]-b[0]*c[2],b[0]*c[1]-b[1]*c[0]};
  I offset=n[0]*a[0]+n[1]*a[1]+n[2]*a[2];
  if(finite(offset))planes.push_back({n,offset});
 }
 int excluded=0;
 if(try_kernel_quartets && !bad){
  try_kernel_quartets=false; // first available set in this geometric construction
  excluded=quartet_exclusions(planes);
 }
 for(int orientation:{1,-1}){
  if(excluded&(orientation>0?1:2))continue;
  array<I,3> bounds;bounds.fill(I{-64.,64.});
  bool empty=false;
  for(const auto &plane:planes){
   auto n=plane.n;I offset=plane.b;
   if(orientation<0){for(I &x:n)x=-x;offset=-offset;}
   I value=n[0]*bounds[0]+n[1]*bounds[1]+n[2]*bounds[2];
   if(finite(value)&&value.l>offset.u){empty=true;break;}
   for(int i=0;i<3;++i){
    if(n[i].l<=0 && n[i].u>=0)continue;
    int j=(i+1)%3,k=(i+2)%3;
    I rhs=(offset-n[j]*bounds[j]-n[k]*bounds[k])/n[i];
    if(!finite(rhs))continue;
    if(n[i].l>0)bounds[i].u=min(bounds[i].u,rhs.u);
    else bounds[i].l=max(bounds[i].l,rhs.l);
    if(bounds[i].l>bounds[i].u){empty=true;break;}
   }
   if(empty)break;
  }
  if(!empty)return false;
 }
 return true;
}
