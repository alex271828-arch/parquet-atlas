struct Words {
 unsigned long long lo=0,hi=0;
 bool any()const{return lo||hi;}
 bool has(int j)const{return ((j>=64?hi:lo)>>(j%64))&1;}
 void put(int j){(j>=64?hi:lo)|=1ull<<(j%64);}
 int pop()const{return __builtin_popcountll(lo)+__builtin_popcountll(hi);}
 static uint64_t prefix_mask(int prefix,int nbits){
  // Lift choices are the low-order bits. Each mask selects bit zero and
  // every 2^nbits-th bit after it in a 64-bit word.
  static constexpr uint64_t stride[]={~0ull,0x5555555555555555ull,0x1111111111111111ull,
                                      0x0101010101010101ull,0x0001000100010001ull,
                                      0x0000000100000001ull,1ull};
  return stride[nbits]<<prefix;
 }
 bool compatible(int prefix,int nbits)const{
  if(nbits==7)return has(prefix);
  return ((lo|hi)&prefix_mask(prefix,nbits))!=0;
 }
 void exclude_prefix(int prefix,int nbits){
  if(nbits==7)(prefix>=64?hi:lo)&=~(1ull<<(prefix%64));
  else{uint64_t keep=~prefix_mask(prefix,nbits);lo&=keep;hi&=keep;}
 }
};
struct SignedCell {int chart,lev;uint64_t x,y;Words words;int tried=-1;};
static bool quick_split=false, first_sign_only=false, use_projected_parent=false;
static Words first_survivor;
static bool export_fiber=false;static int export_id=0;
static ostream* exported=nullptr;

struct Root {int id,chart,word;double xl,xu,yl,yu;};
static vector<Root> known_roots;
static ostream* proof_log=nullptr;
static int proof_chart=0,proof_level=0;static uint64_t proof_x=0,proof_y=0;
static array<I,2> boxfold;
static uint64_t newton_cuts=0,known_hits=0;
static double midpoint(I a){return (a.l+a.u)*.5;}

// 0 means retain the signed word, -1 means disjoint Krawczyk image, and
// 1 means that the sole possible root is a supplied, verified local root.
template<class S> int pair_test(S a,S b,int word){return 0;}
template<> int pair_test<J>(J a,J b,int word){
 if(!a.smooth||!b.smooth)return 0;
 J F[2]={a,b};
 I jac[2][2]={{a.d0,a.d1},{b.d0,b.d1}};
 double A=midpoint(jac[0][0]),B=midpoint(jac[0][1]),D=midpoint(jac[1][0]),E=midpoint(jac[1][1]);
 double det=A*E-B*D;if(det==0||!isfinite(det))return 0;
 double C0[2][2]={{E/det,-B/det},{-D/det,A/det}};
 bool unique=true;
 for(int i=0;i<2;i++){
   bad=false;I k=C(midpoint(boxfold[i]))-C(C0[i][0])*a.p-C(C0[i][1])*b.p;
   double row=0;
   for(int j=0;j<2;j++){
    I e=C(i==j)-C(C0[i][0])*jac[0][j]-C(C0[i][1])*jac[1][j];
    k=k+e*(boxfold[j]-C(midpoint(boxfold[j])));row=up(row+max(abs(e.l),abs(e.u)));
   }
   if(bad||!finite(k))return 0;
   if(k.u<boxfold[i].l||boxfold[i].u<k.l){++newton_cuts;return -1;}
   if(!(row<1))unique=false;
 }
 if(unique)for(const auto&r:known_roots){
  if(r.chart==proof_chart&&r.word==word&&boxfold[0].l<=r.xl&&r.xu<=boxfold[0].u&&boxfold[1].l<=r.yl&&r.yu<=boxfold[1].u){
   ++known_hits;if(proof_log)*proof_log<<proof_chart<<' '<<proof_level<<' '<<proof_x<<' '<<proof_y<<' '<<word<<' '<<r.id<<'\n';
   return 1;
  }
 }
 return 0;
}
template<> int pair_test<T>(T a,T b,int word){
 if(!a.smooth||!b.smooth)return 0;
 double A=midpoint(a.dx),B=midpoint(a.dy),D=midpoint(b.dx),E=midpoint(b.dy);
 double det=A*E-B*D;if(!isfinite(det)||det==0)return 0;
 double M[2][2]={{E/det,-B/det},{-D/det,A/det}};
 I L[2][2]={{a.dx,a.dy},{b.dx,b.dy}},f[2]={a.center+a.rem,b.center+b.rem};
 for(int i=0;i<2;i++){
  bad=false;I k=C(midpoint(boxfold[i]))-C(M[i][0])*f[0]-C(M[i][1])*f[1];
  for(int j=0;j<2;j++)
   k=k+(C(i==j)-C(M[i][0])*L[0][j]-C(M[i][1])*L[1][j])*(boxfold[j]-C(midpoint(boxfold[j])));
  if(!bad&&finite(k)&&(k.u<boxfold[i].l||boxfold[i].u<k.l)){++newton_cuts;return -1;}
 }
 return 0;
}
