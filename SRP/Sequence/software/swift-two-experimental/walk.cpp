// Swift Two interval walk from Swift One, based on Tor 1.0. Arithmetic and local surface predicates adapted from the
// project's Forge 2.0 interval kernel. Each worker has a private instance.
// An inconclusive placement must survive as an entire closed cell.
#include <sstream>
#include <set>
#include <algorithm>
#include <chrono>
#include <ctime>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
using namespace std;
const double inf = numeric_limits<double>::infinity();
struct I {
  double l = 0, h = 0;
  I() = default;
  I(double n) : l(n), h(n) {}
  I(double a, double b) : l(a), h(b) {}
};
// Adjacent IEEE binary64 endpoints for finite doubles, including signed zero.
static_assert(numeric_limits<double>::is_iec559 && sizeof(double)==sizeof(uint64_t));
double step_out(double x,bool up){
  if(x==0.)return up?numeric_limits<double>::denorm_min():-numeric_limits<double>::denorm_min();
  uint64_t q;memcpy(&q,&x,sizeof(q));
  if((x>0)==up)++q;else --q;
  memcpy(&x,&q,sizeof(q));return x;
}
bool zero(I v){return v.l==0. && v.h==0.;}
I ext(double l, double h) {
  if (!isfinite(l) || !isfinite(h))
    return I(-inf, inf);
  return I(step_out(l, false), step_out(h, true));
}
I operator+(I a, I b) { if(zero(a))return b;if(zero(b))return a;return ext(a.l + b.l, a.h + b.h); }
I operator-(I a, I b) { if(zero(a))return {-b.h,-b.l};if(zero(b))return a;return ext(a.l - b.h, a.h - b.l); }
I operator*(I a, I b) { if(zero(a)||zero(b))return I(0);
  double v[] = {a.l * b.l, a.l * b.h, a.h * b.l, a.h * b.h};
  for (auto x : v)
    if (!isfinite(x))
      return I(-inf, inf);
  return ext(*min_element(v, v + 4), *max_element(v, v + 4));
}
I operator/(I a, I b) {
  return b.l > 0 ? a * ext(1 / b.h, 1 / b.l) : I(-inf, inf);
}
I sq(I x) { if(zero(x))return I(0);
  return ext(x.l <= 0 && x.h >= 0 ? 0 : min(x.l * x.l, x.h * x.h),
             max(x.l * x.l, x.h * x.h));
}
bool apart(I x, I y) { return x.h < y.l || y.h < x.l; }
#include "affine.inc"
using P = array<T, 3>;
P operator+(P a, P b) {
  for (int i = 0; i < 3; i++)
    a[i] = a[i] + b[i];
  return a;
}
P operator-(P a, P b) {
  for (int i = 0; i < 3; i++)
    a[i] = a[i] - b[i];
  return a;
}
P operator*(P a, T b) {
  for (int i = 0; i < 3; i++)
    a[i] = a[i] * b;
  return a;
}
T norm(P a) { return sq(a[0]) + sq(a[1]) + sq(a[2]); }
T dot(P a, P b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
P cross(P a, P b) {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}

vector<T> R;
struct Op {
    int type, v, A, B, C;
    int d1, d2, d3, ab, ac, bc, other;
    int left=-1,right=-1;
    T x,y,dx,dy;
    vector<pair<int,int>> checks;
};
vector<Op> program;
vector<vector<pair<int,int>>> incident;
vector<P> points;
vector<bool> placed;
// A strict alternating circuit means the minor great arcs of two face sectors meet.
 // The short arcs have angles strictly between 0 and pi at each regular corner.
 vector<vector<array<int,5>>> arcs;
int strict_sign(T a) {return (a.l>0)-(a.h<0);}
bool crossing(int i) {
 for(auto [v,a,b,c,d]:arcs[i]){if(!placed[v]||!placed[a]||!placed[b]||!placed[c]||!placed[d])continue;
   P x=points[a]-points[v],y=points[b]-points[v],z=points[c]-points[v],w=points[d]-points[v];
   P n=cross(x,y);
   int abc=strict_sign(dot(n,z)),abd=strict_sign(dot(n,w));if(!abc || abd!=-abc)continue;
   n=cross(z,w); int bcd=strict_sign(dot(n,y));if(bcd!=abc)continue;
   if(strict_sign(dot(n,x))==-abc)return true;
 }
 return false;
}

#include "../tor-1.0/walk_surface.inc"
#include "../tor-1.0/walk_local.inc"
T cs[2],sn[2];
T proper(double t, bool cosine) {
  T q(t), den=T(1)+sq(q);
  return cosine ? (T(1)-sq(q))/den : T(2)*q/den;
}
void getangle(int k, int d, int sig, int slot) {
  double a=ldexp(k,-d), b=ldexp(k+1,-d);
  I half(0.5);
  I c=(I(a)+I(b))*half,r=(I(b)-I(a))*half;
  T q=T::form(c,slot==0?r:I(0),slot==1?r:I(0),I(0),{a,b});
  T den=T(1)+sq(q);
  T cosine=(T(1)-sq(q))/den, sine=T(2)*q/den;
  cosine.l=max(cosine.l,proper(b,true).l); cosine.h=min(cosine.h,proper(a,true).h);
  sine.l=max(sine.l,proper(a,false).l); sine.h=min(sine.h,proper(b,false).h);
  cs[slot]=cosine*T(sig&1?-1:1);sn[slot]=sine*T(sig&2?-1:1);
}
void require(bool ok) {
  if (!ok) throw runtime_error("invalid or incomplete walk input");
}

T read_interval(istream& in) {
  double lo, hi;
  require(bool(in >> lo >> hi) && isfinite(lo) && isfinite(hi) && lo <= hi);
  return T(I(lo,hi));
}

// Return +1 if a terminal is certified, 0 if it needs refinement,
// -1 on cancellation. Branch signs are indexed by construction step.
using Terminal = int (*)(const double*, const int*, int, int, int, int);
Terminal terminal;
vector<int> signs;
vector<vector<array<int,4>>> fan_checks;
struct Band {int a,b; double lo,hi;};
vector<vector<Band>> forbidden;
// A four-cycle x,a,y,c of unit neighbors of a vertex b. Distinct a,b,c
// lie on the common unit-sphere circle of x,y. The two unit chords at b
// determine the third chord even in the limit of a folded realization.
bool compatible(int i){
    for(auto [a,b,lo,hi]:forbidden[i]){
        if(!placed[a] || !placed[b])continue;
        T d=norm(points[a]-points[b]);
        if((lo==0 || lo<=d.l) && d.h<=hi)return false;
    }
    for(auto [x,y,a,c]:fan_checks[i]){
        if(!placed[x] || !placed[y] || !placed[a] || !placed[c])continue;
        T u = norm(points[x]-points[y]), v = norm(points[a]-points[c]);
        if(u.l>3 || v.l>3 || apart((T(4)-u)*(T(4)-v),T(4)))return false;
    }
    return true;
}
vector<double> box;
int dimension, depth, quadrant, cell_x, cell_y, first_sphere;
uint64_t cells, nodes, leaves, pruned, unknown, local_nodes;
chrono::steady_clock::time_point deadline;
constexpr int max_depth=29;
#include "../swift-one-experimental/interval/strong.inc"
#include "alternating.inc"

struct Limit {};
uint64_t node_limit, distance_rejections, alternating_lifts, deepest;
vector<vector<I>> spans;
vector<vector<pair<int,I>>> limits;
bool clips(T& v, I bound){
    v.l=max(v.l,bound.l);
    v.h=min(v.h,bound.h);
    return v.l<=v.h;
}
bool reject_distance(){++distance_rejections;return false;}
bool within(int i, const P& p){
    for(const auto& [w,b]:limits[i])if(placed[w]){
        I d(0);
        for(int j=0;j<3;j++)d=d+sq(p[j].box()-points[w][j].box());
        if(apart(d,b))return false;
    }
    return true;
}

void read_program(const char* data) {
    istringstream in(data);
    int n,r;
    require(bool(in>>n>>dimension>>r) && 4<=n && n<=4096 &&
            0<=dimension && dimension<=2 && 1<=r && r<=256);
    R.assign(r+1,T(0));
    for(int i=1;i<=r;i++) R[i]=read_interval(in);
    program.assign(n,Op{}); incident.assign(n,{});
    points.assign(n,P{}); placed.assign(n,false);
    centers.resize(n); arcs.assign(n,{}); piercings.assign(n,{});
    face_corners.clear(); signs.assign(n,0); box.resize(n*6);
    vector<int> at(n,-1);
    int angles=0;first_sphere=n;
    for(int i=0;i<n;i++){
        Op& o=program[i];
        require(bool(in>>o.type>>o.v>>o.A>>o.B>>o.C) &&
                o.v>=0 && o.v<n && at[o.v]==-1);
        auto ready=[&](int w){return w>=0 && w<n && at[w]!=-1;};
        auto code=[&](int k){return k>0 && k<=r;};
        if(o.type!=9) require(ready(o.A) && ready(o.B) && ready(o.C));
        if(o.type==3){
            first_sphere=min(first_sphere,i);
            require(bool(in>>o.d1>>o.d2>>o.d3>>o.ab>>o.ac>>o.bc>>o.other));
            require(code(o.d1) && code(o.d2) && code(o.d3) &&
                    (o.ab==0||code(o.ab)) && (o.ac==0||code(o.ac)) &&
                    (o.bc==0||code(o.bc)) && (o.other==-1||ready(o.other)));
        } else {
            o.x=read_interval(in);o.y=read_interval(in);
            if(o.type==12 || o.type==8){
                require(o.type==(angles==0?12:8));
                ++angles;o.dx=read_interval(in);o.dy=read_interval(in);
            } else require(o.type==2 || o.type==9);
        }
        int count;require(bool(in>>count) && count>=0 && count<=n);
        for(int j=0;j<count;j++){
            int w,t;require(bool(in>>w>>t) && ready(w) && code(t));
            o.checks.emplace_back(w,t);
            incident[o.v].emplace_back(w,t);
            incident[w].emplace_back(o.v,t);
        }
        at[o.v]=i;
    }
    require(angles==dimension);
    int nf;require(bool(in>>nf) && nf>0 && nf<=2*n);
    vector<vector<int>> faces(nf);
    vector<vector<pair<int,int>>> links(n);
    set<pair<int,int>> edges;
    for(auto& f:faces){
        int size;require(bool(in>>size) && size>=3 && size<=n);
        f.resize(size);
        for(int& v:f) require(bool(in>>v) && v>=0 && v<n);
        face_corners.push_back({f[0],f[1],f.back()});
        for(int i=0;i<size;i++){
            int a=f[(i+size-1)%size],b=f[i],c=f[(i+1)%size];
            links[b].emplace_back(a,c);edges.insert(minmax(a,b));
        }
    }
    forbidden.assign(n,{});
    int count=0;
    in>>ws;
    if(!in.eof())require(bool(in>>count) && count>=0);
    for(int j=0;j<count;j++){
        int a,b;double lo,hi;
        require(bool(in>>a>>b>>lo>>hi) && a>=0 && b>=0 && a<n && b<n && a!=b &&
                isfinite(lo) && isfinite(hi) && 0<=lo && lo<=hi);
        forbidden[max(at[a],at[b])].push_back({a,b,lo,hi});
    }
    require(bool(in>>node_limit>>count) && count>=0 && count<=n*(n-1)/2);
    spans.assign(n,vector<I>(n,I(0.,double(n)*n)));
    limits.assign(n,{});
    for(int j=0;j<count;j++){
        int a,b;double lo,hi;
        require(bool(in>>a>>b>>lo>>hi) && 0<=a && a<b && b<n &&
                isfinite(lo) && isfinite(hi) && 0<=lo && lo<=hi);
        spans[a][b]=spans[b][a]=I(lo,hi);
        if(at[b]<at[a])swap(a,b);
        if(lo>0 || hi<5)limits[at[b]].emplace_back(a,I(lo,hi));
    }
    string extra;require(!(in>>extra));
    for(int v=0;v<n;v++){
        for(auto [a,b]:links[v])for(auto [c,d]:links[v]){
            if(a<c && a!=d && b!=c && b!=d)
                arcs[max({at[v],at[a],at[b],at[c],at[d]})].push_back({v,a,b,c,d});
        }
    }
    // Four consecutive distinct points with equal steps on the same
    // circle. The segment joining the two outer ones is parallel to the
    // middle edge. This gives a nonsingular normal when the outer tips
    // of a spherical construction are close together.
    for(auto& o:program)if(o.type==3 && dimension && o.other<0){
        int a=o.A,b=o.B,c=o.C;
        auto edge=[&](int i,int j){return edges.count(minmax(i,j))>0;};
        for(int v=0;v<n;v++)if(v!=a && edge(v,b) && edge(v,c)){
            for(auto [x,z]:links[a])if(edge(v,x) && edge(b,x) && x!=c)
                for(auto [y,w]:links[a])if(y!=b && edge(v,y) && edge(x,y) && edge(y,c)
                        && at[x]<at[o.v] && at[y]<at[o.v]){
                    o.left=x;o.right=y;
                }
        }
    }
    prepare_links(links,at,edges);
    if(dimension)prepare_strong(at,faces);
    prepare_alternating(at,faces);
    fan_checks.assign(n,{});
    set<array<int,4>> seen;
    for(int v=0;v<n;v++){
        for(auto [a,_]:links[v])for(auto [b,t]:links[v]){
            if(a>=b)continue;
            vector<int> opp;
            for(auto [c,w]:links[v])
                if(edges.count(minmax(a,c)) && edges.count(minmax(b,c)))opp.push_back(c);
            for(int x:opp)for(int y:opp)if(x<y && a<x && seen.insert({a,b,x,y}).second)
                fan_checks[max({at[a],at[b],at[x],at[y]})].push_back({a,b,x,y});
        }
    }
    for(const auto& f:faces)for(auto [p,q]:edges){
        if(find(f.begin(),f.end(),p)!=f.end() || find(f.begin(),f.end(),q)!=f.end()) continue;
        for(size_t j=2;j<f.size();j++){
            int a=f[0],b=f[j-1],c=f[j];
            piercings[max({at[a],at[b],at[c],at[p],at[q]})].push_back({a,b,c,p,q});
        }
    }
}

struct Cancel {};
struct Expired {};
bool visit(int i);

// True means at least one branch still requires subdivision. An early
// return can only add work for the children, which rerun the whole walk.
bool next_point(int i, const P& p){
    const Op& o=program[i];
    if(!within(i,p))return reject_distance();
    for(auto [w,r]:o.checks)if(placed[w]){
        I d(0);
        for(int j=0;j<3;j++)d=d+sq(p[j].box()-points[w][j].box());
        if(apart(d,R[r].box()))return false;
        if(o.type!=9 && w!=o.A && w!=o.B && w!=o.C &&
            apart(norm(p-points[w]),R[r]))return false;
    }
    points[o.v]=p;
    placed[o.v]=true;
    bool live=false;
    if(compatible(i)){
        if(crossing(i))++arc_rejections;
        else if(pierces_face(i))++pierce_rejections;
        else if((depth<5 || !folded_crossing(i)))live=visit(i+1);
    }
    placed[o.v]=false;
    return live;
}

bool roots(int i, const P& m, const P& delta){
    signs[i]=1;
    if(next_point(i,m+delta))return true;
    // Before the first finite sphere choice the entire construction is
    // in the fixed face. Its other branch is the global mirror image.
    if(!dimension && i==first_sphere)return false;
    signs[i]=-1;
    return next_point(i,m-delta);
}

bool terminal_box(){
    if(!visible())return false;
    for(size_t v=0;v<points.size();v++){
        if(!placed[v])return true;
        for(int j=0;j<3;j++){
            auto x=points[v][j];
            if(dimension && (x.h-x.l>0.045 || !isfinite(x.h-x.l)))return true;
            box[6*v+2*j]=x.l;
            box[6*v+2*j+1]=x.h;
        }
    }
    ++leaves;
    int status=terminal(box.data(),signs.data(),quadrant,depth,cell_x,cell_y);
    if(status<0)throw Cancel{};
    return status==0;
}

// Near a folded hinge, the default three anchors may coalesce. Keep the
// same angle box. Re-enclose the loose suffix using better conditioned
// triples of prescribed chords, independently of the missing points.
// Forgetting a weak enclosure here is safe: it enlarges the set tested.
bool refit(int count){
    if(!count) return terminal_box();
    if(++local_nodes>4096)return true;
    int label=-1;
    double best=0;
    array<pair<int,int>,3> triple;
    for(size_t i=0;i<points.size();++i)if(!placed[i]){
        const auto& row=incident[i];
        for(size_t j=0;j<row.size();j++)if(placed[row[j].first])
        for(size_t k=0;k<j;k++)if(placed[row[k].first])
        for(size_t l=0;l<k;l++)if(placed[row[l].first]){
            auto a=centers[row[j].first],b=centers[row[k].first],c=centers[row[l].first];
            double area=0;
            for(int r=0;r<3;r++){
                int t=(r+1)%3;
                double z=(b[r]-a[r])*(c[t]-a[t])-(b[t]-a[t])*(c[r]-a[r]);
                area+=z*z;
            }
            if(area>best){
                label=i;best=area;triple={row[j],row[k],row[l]};
            }
        }
    }
    if(label<0)return true;
    auto [x,y,z]=triple;
    P a=points[x.first], u=points[y.first]-a, v=points[z.first]-a;
    P w=cross(u,v);
    T uu=norm(u),vv=norm(v),uv=dot(u,v),D=norm(w);
    if(!(D.l>0))return true;
    T r=R[x.second], p=(r-R[y.second]+uu)*T(.5), q=(r-R[z.second]+vv)*T(.5);
    T s=(p*vv-q*uv)/D,t=(q*uu-p*uv)/D, h=(r-s*p-t*q)/D;
    if(h.h<0)return false;
    P m=a+u*s+v*t,d=w*root(h);
    auto test=[&](const P& point){
        for(auto [i,code]:incident[label])
            if(placed[i] && apart(norm(point-points[i]),R[code]))return false;
        points[label]=point;
        for(int j=0;j<3;++j)centers[label][j]=(point[j].l+point[j].h)*0.5;
        placed[label]=true;
        bool possible=refit(count-1);
        placed[label]=false;
        return possible;
    };
    return test(m+d) || test(m-d);
}

bool finish(){
    if(dimension && depth>=8 && strong_reject())return false;
    if(!dimension || depth<11)return terminal_box();
    vector<int> loose;
    for(size_t v=0;v<points.size();v++){
        bool bad=!placed[v];
        if(!bad)for(const auto& x:points[v])bad |= !(x.h-x.l<=0.045);
        if(bad)loose.push_back(v);
    }
    if(loose.empty() || loose.size()>8)return terminal_box();
    if(!visible())return false;
    auto original=points;
    auto known=placed;
    auto oldcenters=centers;
    for(int v:loose)placed[v]=false;
    bool live=refit(loose.size());
    points.swap(original);
    placed.swap(known);
    centers.swap(oldcenters);
    return live;
}

bool singular(int i){
    if(dimension)return visit(i+1);
    // For a finite walk, hand the exact prefix back to FLINT and traverse
    // the remaining signs there. No floating tolerance resolves a pivot.
    fill(signs.begin()+i,signs.end(),0);
    ++leaves;
    int status=terminal(box.data(),signs.data(),quadrant,-1,i,0);
    if(status<0)throw Cancel{};
    return status==0;
}

bool visit(int i){
    if(node_limit && nodes>=node_limit)throw Limit{};
    ++nodes;
    if((nodes&1023)==0 && chrono::steady_clock::now()>=deadline)throw Expired{};
    if(i==(int)program.size())return finish();
    if(dimension && ++local_nodes>2048 && depth<max_depth)return true;
    const Op& o=program[i];
    signs[i]=0;
    if(o.type==9)return next_point(i,{o.x,o.y,T(0)});
    if(!placed[o.A] || !placed[o.B] || !placed[o.C])return visit(i+1);
    P a=points[o.A],u=points[o.B]-a,v=points[o.C]-a;
    if(o.type==2)return next_point(i,a+u*o.x+v*o.y);
    if(o.type==12 || o.type==8){
        int angle=o.type==12?0:1;
        return next_point(i,a+u*o.x+(v+u*o.dx)*(o.y*cs[angle])+cross(u,v)*(o.dy*sn[angle]));
    }
    P forced;
    if(alternating_point(o,forced)){
        ++alternating_lifts;
        return next_point(i,forced);
    }
    T uu=o.ab ? R[o.ab] : norm(u), vv=o.ac ? R[o.ac] : norm(v);
    T uv=o.bc ? (uu+vv-R[o.bc])*T(.5) : dot(u,v);
    if(!clips(uu,spans[o.A][o.B]) || !clips(vv,spans[o.A][o.C]))return reject_distance();
    if(!o.bc){
        I bound=(uu.box()+vv.box()-spans[o.B][o.C])*I(.5);
        if(!clips(uv,bound))return reject_distance();
    }
    if(o.ab==1 && o.ac==1 && o.d1==1 && o.d2==1 && o.d3==1){
        // Three distinct unit-distance neighbors of a common point
        // cannot be collinear. In a realization uv is in [-1/2,1).
        if(uv.h<-.5 || uv.l>1)return false;
        uv.l=max(-.5,uv.l);uv.h=min(1.,uv.h);
        T plus=T(1)+uv,minus=T(1)-uv;
        P m=a+(u+v)*(T(.5)/plus);
        if(o.other>=0 && placed[o.other])return next_point(i,m*T(2)-points[o.other]);
        if(o.left>=0 && placed[o.left] && placed[o.right]){
            P normal = cross(u+v,points[o.left]-points[o.right]);
            T r = (T(1)+T(2)*uv)/(T(4)*sq(plus));
            return roots(i,m,normal*root(r));
        }
        if(dimension && uv.h>0.97){
            P delta;
            if(strong_pivot(o,u+v,uv,delta))return roots(i,m,delta);
            // Three adjacent edges of a unit square have equilateral
            // tips B,A,C, with A unit from B and C. In square coordinates
            // A=(1/2,b,c), B=(x,1/2,z), C=(1-y,1/2,w). Both (x,z) and
            // (y,w) solve x²+z²=3/4, x+2cz=b. If equal, B-C is parallel
            // to the bottom edge. Otherwise B-C=(-H,0,±2√H)/(1+4c²)
            // with H=3(1+4c²)/4-b²=2b(3-2b). Injectivity allows division
            // by √H on this second branch. Keep all three possible axes.
            for(auto [l,r,e]:strong::caps[o.v]){
                if(!placed[l] || !placed[r] || !placed[e])continue;
                P X=points[r]-points[l],Y=points[e]-points[l],Z=cross(X,Y);
                T b=norm(points[o.A]-points[l])*T(.5);
                T H=T(2)*b*(T(3)-T(2)*b);
                if(H.h<0)return false;
                array<P,3> axes={X, X*root(H)+Z*T(2), X*root(H)-Z*T(2)};
                T height2=(T(1)+T(2)*uv)/(T(2)*(T(1)+uv));
                bool valid=true;
                for(P& axis:axes){
                    axis=cross(u+v,axis);
                    T den=norm(axis);
                    if(!(den.l>0)){valid=false;break;}
                    axis=axis*root(height2/den);
                }
                if(valid){
                    for(const P& step:axes)if(roots(i,m,step))return true;
                    return false;
                }
            }
        }
        if(!(minus.l>0))return singular(i);
        T h=(T(1)+T(2)*uv)/(T(2)*minus*sq(plus));
        if(h.h<0)return false;
        return roots(i,m,cross(u,v)*root(h));
    }
    // Spherical distance walk at A. The unknown diagonal determines
    // z = B.C in unit ray coordinates. Its allowable range is independent
    // of the angles of the rest of the surface. Use the factored Gram
    // minor, avoiding two ill-conditioned divisions in a height test.
    if(o.ab==1 && o.ac==1 && o.d1==1){
        T p=T(1)-R[o.d2]*T(.5), q=T(1)-R[o.d3]*T(.5);
        T mid=p*q, rad2=(T(1)-sq(p))*(T(1)-sq(q));
        if(rad2.h<0)return reject_distance();
        double extent=rootI(rad2.box()).h;
        if(!clips(uv,mid.box()+I(-extent,extent)))return reject_distance();
        T g=rad2-sq(uv-mid);
        if(g.h<0)return reject_distance();
        T den=T(1)-sq(uv);
        if(den.l>0){
            T inv=T(1)/den;
            P m=a+u*p+(v-u*uv)*((q-p*uv)*inv);
            if(o.other>=0 && placed[o.other])return next_point(i,m*T(2)-points[o.other]);
            return roots(i,m,cross(u,v)*(root(g)*inv));
        }
    }
    P w=cross(u,v);
    T D=uu*vv-sq(uv),dd=norm(w);
    D.l=max(D.l,dd.l);D.h=min(D.h,dd.h);
    if(D.h<D.l || D.h<0)return false;
    if(!(D.l>0))return singular(i);
    if(o.other>=0 && placed[o.other]){
        P b=points[o.other];
        return next_point(i,b+w*(T(2)*dot(w,a-b)/D));
    }
    T p=(R[o.d1]-R[o.d2]+uu)*T(.5), q=(R[o.d1]-R[o.d3]+vv)*T(.5);
    T s=(p*vv-q*uv)/D, t=(q*uu-p*uv)/D, h=(R[o.d1]-s*p-t*q)/D;
    if(h.h<0)return false;
    return roots(i,a+u*s+v*t,w*root(h));
}

bool scan(int q, int d, int x, int y){
    ++cells;deepest=max(deepest,uint64_t(d));
    depth=d;quadrant=q;cell_x=x;cell_y=y;
    if(dimension)getangle(x,d,q%4,0);
    if(dimension==2)getangle(y,d,q/4,1);
    local_nodes=0;
    if(!visit(0)){++pruned;return true;}
    if(d==max_depth || dimension==0){++unknown;return false;}
    for(int i=0;i<2;i++)for(int j=0;j<(dimension==2?2:1);j++){
        if(!scan(q,d+1,2*x+i,2*y+j))return false;
    }
    return true;
}

// One process per worker. No file protocol or subprocess launch per cell.
extern "C" int tor_search(const char* data, double seconds, Terminal fn, uint64_t* counts){
    chain_rejections=fold_rejections=arc_rejections=pierce_rejections=0;
    distance_rejections=alternating_lifts=deepest=0;
    terminal=fn;cells=nodes=leaves=pruned=unknown=0;
    int code=0;
    try {
        deadline=!isfinite(seconds)?chrono::steady_clock::time_point::max():
         chrono::steady_clock::now()+chrono::duration_cast<chrono::steady_clock::duration>(
            chrono::duration<double>(min(seconds,1.e8)));
        read_program(data);
        // Reflection in the fixed face switches the sign of the first sine.
        // Geometry restores both orientations after checking the whole metric.
        for(int q=0;q<(dimension==2?16:dimension==1?4:1);q++){
            if(q&2)continue;
            if(!scan(q,0,0,0)){code=1;break;}
        }
    } catch(const Limit&){code=5;} catch(const Expired&){code=2;} catch(const Cancel&){code=3;}
      catch(const exception&){code=4;}
    counts[0]=cells;counts[1]=nodes;counts[2]=leaves;counts[3]=pruned;counts[4]=unknown;
    counts[5]=arc_rejections;counts[6]=pierce_rejections;
    counts[7]=chain_rejections;counts[8]=fold_rejections;
    counts[9]=distance_rejections;counts[10]=alternating_lifts;counts[11]=deepest;counts[12]=code==5;
    if(code==1){
        counts[13]=quadrant; counts[14]=cell_x; counts[15]=cell_y;
    }
    return code;
}
