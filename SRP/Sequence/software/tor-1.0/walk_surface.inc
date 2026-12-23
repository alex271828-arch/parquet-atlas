// Each triangle is contained in a convex regular face. A strictly interior
// intersection with the relative interior of a disjoint map edge is forbidden.
using Five = array<int,5>;
using V3 = array<double,3>;
vector<vector<Five>> piercings;
vector<V3> centers;

double orient_center(int a,int b,int c,int d) {
  auto &A=centers[a], &B=centers[b], &C=centers[c], &D=centers[d];
  double ux=B[0]-A[0], uy=B[1]-A[1], uz=B[2]-A[2];
  double vx=C[0]-A[0], vy=C[1]-A[1], vz=C[2]-A[2];
  double wx=D[0]-A[0], wy=D[1]-A[1], wz=D[2]-A[2];
  return (uy*vz-uz*vy)*wx + (uz*vx-ux*vz)*wy + (ux*vy-uy*vx)*wz;
}
int exact_orient(int a,int b,int c,int d) {
  return strict_sign(dot(cross(points[b]-points[a],points[c]-points[a]),points[d]-points[a]));
}
bool pierces_face(int i) {
 int label=program[i].v;
 for(int j=0;j<3;j++) centers[label][j]=(points[label][j].l+points[label][j].h)*0.5;
 for(auto row : piercings[i]) {
  auto [a,b,c,p,q]=row;
  if(!placed[a]||!placed[b]||!placed[c]||!placed[p]||!placed[q])continue;
  // Floating tests can only skip a candidate. Every exclusion below uses five strict interval signs.
  if(!(orient_center(a,b,c,p)*orient_center(a,b,c,q)<0)) continue;
  double ab=orient_center(p,q,a,b),bc=orient_center(p,q,b,c),ca=orient_center(p,q,c,a);
  if(!(ab*bc>0 && ab*ca>0)) continue;
  int s=exact_orient(a,b,c,p);
  if(s==0 || exact_orient(a,b,c,q)!=-s) continue;
  s=exact_orient(p,q,a,b);
  if(s!=0 && exact_orient(p,q,b,c)==s && exact_orient(p,q,c,a)==s) {
     return true;
  }
 }
 return false;
}
// A visibility point belongs to all consistently oriented closed face halfspaces.
// Select candidate nonnegative multipliers by an ordinary floating LP, then
// verify the weighted necessary inequality using outward geometric enclosures.
struct FacePlane {array<int,3> v;array<double,4> plane;};
vector<array<int,3>> face_corners;
vector<pair<int,double>> dual_weights(const vector<FacePlane>& planes,int sign,double R) {
  const int m=int(planes.size())+3, n=4;
  vector<array<double,5>> tab(m+1);vector<int> basic(m);array<int,4> nonbasic{0,1,2,3};
  double shift=2;
  for(const auto &f:planes){auto a=f.plane;double s=0;for(int j=0;j<3;j++)s+=abs(a[j]);shift=max(shift,abs(a[3])+R*s+2);}
  for(int i=0;i<m;i++){
    basic[i]=n+i;
    if(i<int(planes.size())) {
      auto a=planes[i].plane;
      for(int j=0;j<3;j++)tab[i][j]=sign*a[j];
      tab[i][3]=1;tab[i][4]=shift+sign*(a[3]+R*(a[0]+a[1]+a[2]));
    }else{tab[i][i-int(planes.size())]=1;tab[i][4]=2*R;}
  }
  tab[m][3]=-1;
  for(int iter=0;iter<120;iter++){
    int s=0;for(int j=1;j<n;j++) if(tab[m][j]<tab[m][s])s=j;
    if(tab[m][s]>=-1e-10){
      if(!(tab[m][4]<shift-1e-9))return {};
      vector<pair<int,double>> weights;
      for(int j=0;j<n;j++){
        int k=nonbasic[j]-n;double w=tab[m][j];
        if(k>=0 && k<int(planes.size()) && w>0 && isfinite(w))weights.emplace_back(k,w);
      }return weights;
    }
    int r=-1;double ratio=1e300;
    for(int i=0;i<m;i++)if(tab[i][s]>1e-11){
      double q=tab[i][4]/tab[i][s];
      if(q<ratio || (q==ratio && (r<0||basic[i]<basic[r]))){ratio=q;r=i;}
    }
    if(r<0)return {};
    double inv=1/tab[r][s];
    for(int i=0;i<=m;i++)if(i!=r)
      for(int j=0;j<=n;j++)if(j!=s)tab[i][j]-=tab[r][j]*tab[i][s]*inv;
    for(int j=0;j<=n;j++)if(j!=s)tab[r][j]*=inv;
    for(int i=0;i<=m;i++)if(i!=r)tab[i][s]*=-inv;
    tab[r][s]=inv;swap(basic[r],nonbasic[s]);
  }
  return {};
}
bool weight_contradiction(const vector<FacePlane>& f,const vector<pair<int,double>>& weights,int sign){
  P sum{T(0),T(0),T(0)};T offset(0);vector<P> normals;vector<T> offsets;
  for(auto [i,w]:weights){
    auto [a,b,c]=f[i].v;P n=cross(points[b]-points[a],points[c]-points[a])*T(sign);
    T d=dot(n,points[a]);sum=sum+n*T(w);offset=offset+d*T(w);
    normals.push_back(n);offsets.push_back(d);
  }
  // Four normals give exact cancelling cofactor weights. Certify their signs
  // for this entire box before using the resulting strictly negative offset.
  if(normals.size()==4){
    vector<T> co;int first=0;bool uniform=true;
    for(int i=0;i<4;i++){
      auto x=dot(normals[(i+1)%4],cross(normals[(i+2)%4],normals[(i+3)%4]))*T(i%2?-1.:1.);
      int s=strict_sign(x);if(i==0)first=s;
      if(!s||s!=first){uniform=false;break;}co.push_back(x);
    }
    if(uniform){T total(0);for(int i=0;i<4;i++)total=total+co[i]*offsets[i];if((total*T(first)).h<0)return true;}
  }
  // Every unit edge connects two vertices; from the fixed corner at the origin
  // each lies at distance <= n-1. Any kernel point lies in their convex hull.
  I slack=offset.box();double radius=points.size();
  for(int j=0;j<3;j++)slack=slack+I(-radius,radius)*sum[j].box();
  return slack.h<0;
}

bool visible(){
  vector<FacePlane> fs;double radius=points.size();
  for(auto v:face_corners){
    auto [a,b,c]=v;if(!placed[a]||!placed[b]||!placed[c])continue;
    V3 A,B,C,u,w,n;double dd=0;
    for(int j=0;j<3;j++){A[j]=centers[a][j];B[j]=centers[b][j];C[j]=centers[c][j];u[j]=B[j]-A[j];w[j]=C[j]-A[j];}
    for(int j=0;j<3;j++){int x=(j+1)%3,y=(j+2)%3;n[j]=u[x]*w[y]-u[y]*w[x];dd+=A[j]*n[j];}
    if(isfinite(dd))fs.push_back({v,{n[0],n[1],n[2],dd}});
  }
  if(fs.size()<4)return true;
  auto plus=dual_weights(fs,1,radius);if(plus.empty())return true;
  auto minus=dual_weights(fs,-1,radius);if(minus.empty())return true;
  return !(weight_contradiction(fs,plus,1) && weight_contradiction(fs,minus,-1));
}
