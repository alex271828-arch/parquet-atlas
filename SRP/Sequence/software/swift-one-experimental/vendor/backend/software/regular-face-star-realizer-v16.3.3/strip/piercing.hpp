// Included inside Chart<S>. Only an interval proof can reject a cell.
struct PiercingRow { uint64_t mask; int v[5]; bool sectors; };
static constexpr PiercingRow piercing_rows[]={PIERCING_ROWS};
template<class N> using Vec3=array<N,3>;
template<class N>
static N volume(const Vec3<N>& p,const Vec3<N>& q,const Vec3<N>& r,const Vec3<N>& s){
 Vec3<N> a,b,c;
 for(int i=0;i<3;++i){a[i]=q[i]-p[i];b[i]=r[i]-p[i];c[i]=s[i]-p[i];}
 return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0]);
}
static int strict_sign(double x){return int(x>0)-int(x<0);}
static int strict_sign(I x){return finite(x)?int(x.l>0)-int(x.u<0):0;}
template<class N> static bool pierces(const array<Vec3<N>,5>& p){
 const auto& [a,b,c,d,e]=p;
 int side=strict_sign(volume(c,d,e,a));
 if(!side || strict_sign(volume(c,d,e,b))!=-side)return false;
 int wedge=strict_sign(volume(a,b,c,d));
 return wedge && strict_sign(volume(a,b,d,e))==wedge && strict_sign(volume(a,b,e,c))==wedge;
}
// Cofactors of four directed rays about o give their linear dependence.
template<class N> static bool crossed_sectors(const array<Vec3<N>,5>& p){
 const auto& [o,a,b,c,d]=p;
 int sign=strict_sign(volume(o,b,c,d)); // coefficient of a
 return sign && strict_sign(volume(o,a,c,d))==-sign &&  // coefficient of b
        strict_sign(volume(o,a,b,d))==-sign && strict_sign(volume(o,a,b,c))==sign;
}
bool proved_piercing(const PiercingRow& row){
 array<Vec3<double>,5> m;
 for(int i=0;i<5;++i)for(int j=0;j<3;++j){I x=P[row.v[i]][j];m[i][j]=(x.l+x.u)*.5;}
 // Midpoints only skip unpromising rows. Their signs have no proof value.
 if(row.sectors ? !crossed_sectors(m) : !pierces(m))return false;
 array<Vec3<I>,5> q;
 for(int i=0;i<5;++i)for(int j=0;j<3;++j)q[i][j]=I(P[row.v[i]][j]);
 bool yes=(row.sectors ? crossed_sectors(q) : pierces(q)) && !bad;
 bad=false; // caller entered with a clean flag; an inconclusive optional test has no side effects
 return yes;
}
struct PiercingCache {
 uint64_t available=0,calls=0;
 size_t successful=0;
 vector<int> rows;
};
PiercingCache piercing_cache[64];
void know(int v){
 known|=1ULL<<v;
 if(bad)return;
 auto& cache=piercing_cache[v];
 if(cache.available!=known){
  cache.available=known;cache.calls=0;cache.successful=0;cache.rows.clear();
  for(size_t i=0;i<sizeof(piercing_rows)/sizeof(*piercing_rows);++i){
   const auto mask=piercing_rows[i].mask;
   if((mask&(1ULL<<v)) && (mask&known)==mask)cache.rows.push_back(int(i));
  }
 }
 // Most cells first try only previously successful rows for this vertex.
 // Periodically try the whole list. Missing a crossing just retains the cell.
 size_t n=(cache.calls++%32)==0?cache.rows.size():cache.successful;
 for(size_t j=0;j<n;++j){
  if(!proved_piercing(piercing_rows[cache.rows[j]]))continue;
  if(j>=cache.successful){swap(cache.rows[j],cache.rows[cache.successful]);j=cache.successful++;}
  swap(cache.rows[0],cache.rows[j]);
  throw Empty{};
 }
}
