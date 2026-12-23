// Included inside namespace fp. A full incoming fold pair must occur in
// the target outer cover. No matching assumes a spatial symmetry.
struct ImageTree {
 struct Node{int child[4]={};uint64_t mask=0;};
 std::vector<Node> tree;int depth=0;
 void build(const uint64_t* rows,int n,int d){depth=d;tree.clear();tree.resize(4);
  for(int j=0;j<n;j++,rows+=5){
   int k=int(rows[0]*2+rows[1]);tree[k].mask|=rows[4];
   for(int h=depth-1;h>=0;h--){int side=((rows[2]>>h)&1)*2+((rows[3]>>h)&1);
     int child=tree[k].child[side];if(!child){child=tree.size();tree[k].child[side]=child;tree.emplace_back();}
     k=child;tree[k].mask|=rows[4];
   }
  }
 }
 bool hit(int node,int x,int y,int size,const int q[4],uint64_t mask)const{
   if(!(tree[node].mask&mask) || x>q[1]||y>q[3]||x+size<=q[0]||y+size<=q[2])return false;
   if(size==1||(q[0]<=x&&x+size-1<=q[1]&&q[2]<=y&&y+size-1<=q[3]))return true;
   const int a=size/2;
   for(int i=0;i<4;i++){int next=tree[node].child[i];if(next&&hit(next,x+(i>>1)*a,y+(i&1)*a,a,q,mask))return true;}
   return false;
 }
 bool bins(const A& co,const A& si,int c,int& lo,int& hi)const{
     I raw=c?-co.range:co.range,cosine=cut(raw,{0,1});if(empty(cosine))return false;
     I t=cut(si.range/(I(1)+cosine),{-1,1});if(empty(t))return false;
     I ids=(t+I(1))*I(std::ldexp(1.,depth-1));
     lo=std::max(0,int(std::ceil(ids.l))-1);hi=std::min((1<<depth)-1,int(std::floor(ids.h)));return lo<=hi;
 }
 bool any(const AC& a,const AC& b,uint64_t mask)const{
  for(int x=0;x<2;x++)for(int y=0;y<2;y++){int q[4];if(bins(a.c,a.s,x,q[0],q[1])&&bins(b.c,b.s,y,q[2],q[3])&&hit(2*x+y,0,0,1<<depth,q,mask))return true;}return false;
 }
};
static ImageTree target;
struct FoldMap{int a,b,l,r,kind;I x,y,h,k,sn;};
static FoldMap maps[2];static std::vector<std::array<int,4>> sign_sites;
static std::vector<int> sign_arrival;static int angles_stage[2],port_stage,port_active=0;
static AC eval_angle(const Pos& P,const FoldMap& op){
 if(op.kind==0){
  const auto E=neg(P[op.b],P[op.a]),U=neg(P[op.l],P[op.a]),V=neg(P[op.r],P[op.a]);
  // Parent to child about cyclic edge a->b. For any off-edge tips,
  // cos θ = (|p-q|² - dx² - h²-k²)/(2hk), sin θ = det(E,p−a,q−a)/(hk)
  // with the angle convention M = c*N - s*(E×N).
  A c=(distance(P[op.l],P[op.r])-A(sq(op.x-op.y)+sq(op.h)+sq(op.k)))/A(I(2)*op.h*op.k);
  A si=dp(cp(E,U),V)/A(op.h*op.k);
  return {c,si};
 }
 // Cone about e at a regular contact: e=(b-a), f=(l-a), x=(r-a).
 auto e=neg(P[op.b],P[op.a]),f=neg(P[op.l],P[op.a]),x=neg(P[op.r],P[op.a]);
 auto tangent=times(A(1)/A(op.h),neg(f,times(A(op.x),e)));
 return {dp(x,tangent)/A(op.k),dp(x,cp(e,tangent))/A(op.k)};
}
static bool port_pass(int i,const Pos& pts){
 if(i<port_stage || (i!=port_stage&&std::find(sign_arrival.begin(),sign_arrival.end(),i)==sign_arrival.end()))return true;
 auto X=eval_angle(pts,maps[0]),Y=eval_angle(pts,maps[1]);uint64_t eligible=UINT64_MAX;
 for(size_t bit=0;bit<sign_sites.size();bit++)if(sign_arrival[bit]<=i){
     auto s=sign_sites[bit];auto det=dp(neg(pts[s[3]],pts[s[0]]),cp(neg(pts[s[1]],pts[s[0]]),neg(pts[s[2]],pts[s[0]])));
     int v=sign(det.range);if(v)eligible&=masks[bit][v>0];
 }
 return target.any(X,Y,eligible);
}
