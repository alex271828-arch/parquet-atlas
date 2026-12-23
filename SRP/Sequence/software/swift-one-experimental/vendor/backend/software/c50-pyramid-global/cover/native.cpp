#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

// Outward IEEE binary64 operations. The compiler disables contraction and
// unsafe reassociation. Nonfinite arithmetic always yields a wide interval.
struct I { double l,h; I(double n=0):l(n),h(n){} I(double a,double b):l(a),h(b){} };
const double inf=std::numeric_limits<double>::infinity();
static I wide(){return I(-inf,inf);}
static double next(double x,bool up){
    if(!std::isfinite(x))return x;
    if(x==0)return up?std::numeric_limits<double>::denorm_min():-std::numeric_limits<double>::denorm_min();
    uint64_t bits;std::memcpy(&bits,&x,sizeof(x));
    if((x>0)==up)++bits;else --bits;
    std::memcpy(&x,&bits,sizeof(x));return x;
}
static I out(double l,double h){
    if(!std::isfinite(l)||!std::isfinite(h)||l>h)return wide();
    return {next(l,false),next(h,true)};
}
static I operator+(I a,I b){return out(a.l+b.l,a.h+b.h);}
static I operator-(I a,I b){return out(a.l-b.h,a.h-b.l);}
static I operator-(I a){return {-a.h,-a.l};}
static I operator*(I a,I b){
    if(!(std::isfinite(a.l)&&std::isfinite(a.h)&&std::isfinite(b.l)&&std::isfinite(b.h)))return wide();
    double x=a.l*b.l,y=a.l*b.h,z=a.h*b.l,w=a.h*b.h;
    return out(std::min({x,y,z,w}),std::max({x,y,z,w}));
}
static I operator/(I a,I b){
    if(!(b.l>0 || b.h<0))return wide();
    return a*out(1/b.h,1/b.l);
}
static I sq(I a){
    if(!std::isfinite(a.l)||!std::isfinite(a.h))return {0,inf};
    double t=a.l*a.l,u=a.h*a.h;
    return {a.l<=0&&a.h>=0?0:next(std::min(t,u),false),next(std::max(t,u),true)};
}
static I root(I a){
    if(a.h<0)return wide();
    return {a.l<=0?0:next(std::sqrt(a.l),false),next(std::sqrt(a.h),true)};
}
static I cut(I a,I b){return {std::max(a.l,b.l),std::min(a.h,b.h)};}
static bool empty(I a){return a.l>a.h;}
static bool nonzero(I a){return a.l>0||a.h<0;}
static I unit(I a){return cut(a,{-1,1});}
using V=std::array<I,3>;
static V plus(V a,V b){for(int j=0;j<3;++j)a[j]=a[j]+b[j];return a;}
static V minus(V a,V b){for(int j=0;j<3;++j)a[j]=a[j]-b[j];return a;}
static V scale(I z,V a){for(I& x:a)x=z*x;return a;}
static I dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
static I norm(V a){return sq(a[0])+sq(a[1])+sq(a[2]);}
static V cross(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
static I any{-1,1};
static I coeff[4][10],cs[5],ss[5],gap[5],phi,invroot3;
static I xy(int i,int d){double w=std::ldexp(1.5,-d);return {-.5+w*i,-.5+w*(i+1)};}
static I tc(int i,int d){double w=std::ldexp(2.,-d);return {-1+w*i,-1+w*(i+1)};}
extern "C" void init(const double *v){
    auto read=[&](){I a{v[0],v[1]};v+=2;return a;};
    for(auto& row:coeff)for(I& a:row)a=read();
    for(auto p:{cs,ss,gap})for(int j=0;j<5;++j)p[j]=read();
    phi=read();invroot3=read();
}
using M=std::array<std::array<I,3>,3>;
struct Geometry { V rays[5],b[5],w[5],bases[4];M mat[5]; };
static bool prepare(I u,I v,int fan,Geometry& g){
    I D=I(.75)-sq(u)-sq(v)+u*v;
    // Alternative two completed-square forms of the same fan determinant.
    D=cut(D,I(.75)*(I(1)-sq(u))-sq(v-I(.5)*u));
    D=cut(D,I(.75)*(I(1)-sq(v))-sq(u-I(.5)*v));
    if(D.h<0||empty(D))return false;
    I hu=root(I(1)-sq(u)),hv=root(I(1)-sq(v));
    I r3y=unit((I(.5)-u*v)/hu);
    I r3z=cut(root(D)/hu,{0,1});
    if(empty(r3z)||empty(r3y))return false;
    if(fan&1)r3z=-r3z;
    I r1z=root((I(1)+I(2)*u)/(I(2)*(I(1)+u)));
    I r4s=root((I(1)+I(2)*v)/(I(2)*(I(1)+v)));
    if(fan&2)r1z=-r1z;
    if(fan&4)r4s=-r4s;
    V* R=g.rays;
    R[0]={1,0,0};R[2]={u,hu,0};
    R[1]={.5,I(.5)*root((I(1)-u)/(I(1)+u)),r1z};R[3]={v,r3y,r3z};
    I vy=unit(r3y/hv),vz=unit(r3z/hv),k=I(.5)/(I(1)+v);
    R[4]={.5,unit(k*r3y-r4s*vz),unit(k*r3z+r4s*vy)};
    for(auto& row:g.rays)for(auto& a:row)if(empty(a))return false;
    for(int i=0;i<5;++i){
        int m=(i+4)%5,j=(i+1)%5;V a=R[m],b=R[i],c=R[j];
        I z=i==1?u:i==4?v:cut(dot(a,c),{-.5,1});
        if(empty(z))return false;
        I absT=root((I(1)-z)*(z+I(.5))),T;
        if(i==1)T=(fan&2)?absT:-absT;
        else if(i==4)T=(fan&4)?-absT:absT;
        else {T=cut(dot(a,cross(b,c)),{-absT.h,absT.h});
              if(T.l>0)T=cut(T,absT);else if(T.h<0)T=cut(T,-absT);}
        if(empty(T))return false;
        M A{{{{-z,(I(1)-z)*invroot3,I(2)*T*invroot3}},
             {{(z-I(1))*invroot3,(I(2)+z)/I(3),-I(2)*T/I(3)}},
             {{-I(2)*T*invroot3,-I(2)*T/I(3),(I(1)-I(4)*z)/I(3)}}}};
        for(int h=0;h<3;++h)for(int k2=0;k2<3;++k2)
            g.mat[i][h][k2]=A[h][k2]*(h==0?-cs[m]:ss[m])*(k2==0?cs[i]:ss[i]);
        g.b[i]=scale(invroot3,plus(b,c));g.w[i]=scale(I(2)*invroot3,cross(c,b));
    }
    for(int k=0;k<4;++k){
        V base{};for(int i=0;i<5;++i)if(coeff[k][i].l!=0||coeff[k][i].h!=0)
            base=plus(base,scale(coeff[k][i],R[i]));
        g.bases[k]=base;
    }
    return true;
}
struct CS{I c,s;bool viable=true;};
static CS compact(I t,int chart){
    I den=I(1)+sq(t);I co=(I(1)-sq(t))/den;if(chart)co=-co;
    return {unit(co),unit(I(2)*t/den),true};
}
static void turn(const Geometry& G,int eq,bool reverse,CS prev,CS& pos,CS& neg){
    if(!prev.viable){pos.viable=neg.viable=false;return;}
    const auto& M=G.mat[eq];I a[3];
    for(int k=0;k<3;++k)a[k]=reverse?M[k][0]+prev.c*M[k][1]+prev.s*M[k][2]:
                                     M[0][k]+prev.c*M[1][k]+prev.s*M[2][k];
    int panel=reverse?(eq+4)%5:eq;
    I h=unit(a[0]/cs[panel]);
    I den=cut(sq(a[1])+sq(a[2]),sq(ss[panel])*(I(1)-sq(h)));
    I target=gap[eq]-a[0];
    I disc=cut(den-sq(target),I(1)-sq(cs[panel])-sq(gap[eq])+I(2)*cs[panel]*gap[eq]*h-sq(h));
    if(empty(h)||empty(den)||empty(disc)||disc.h<0){pos.viable=neg.viable=false;return;}
    I height=root(disc);
    for(int sign:{1,-1}){
        CS &z=sign==1?pos:neg;
        if(den.l<=0){z={any,any,true};continue;}
        I s=sign==1?height:-height;
        z.c=unit((target*a[1]-s*a[2])/den);
        z.s=unit((target*a[2]+s*a[1])/den);
        if(nonzero(a[1]))z.c=cut(z.c,(target-a[2]*z.s)/a[1]);
        if(nonzero(a[2]))z.s=cut(z.s,(target-a[1]*z.c)/a[2]);
        z.viable=!empty(z.c)&&!empty(z.s);
    }
}
static V normal(const Geometry& G,int i,CS p){
    return plus(scale(p.c,G.b[i]),scale(p.s,G.w[i]));
}
static bool outside(const Geometry& G,const V *normals){
    V X[4];
    for(int k=0;k<4;++k){X[k]=G.bases[k];
        for(int i=0;i<5;++i){I a=coeff[k][i+5];
            if(a.l!=0||a.h!=0)X[k]=plus(X[k],scale(a,normals[i]));}}
    V e=X[0], f=X[1], p=X[2], q=X[3];
    I s=norm(p), q2=norm(q);if(s.l>3||s.h<=0)return true;
    // e,f are unit rays, and their fixed sector is 108 degrees. The support
    // p lies a unit distance from e; the intersection range below is exact.
    V n=cross(e,p),W=plus(scale(I(2)-s,e),p);
    I k=(I(2)-phi)/I(2);
    I L=(sq(phi)-I(1)+(I(1)-phi)*q2)/I(2)+dot(e,q);
    V w=minus(scale(k,q),scale(L,f));I v=L-k*dot(q,f);
    I a=dot(q,W)-(I(4)-s)*q2/I(2),b=dot(w,W)-(I(4)-s)*v;
    I c=dot(q,n),d=dot(w,n);
    if(nonzero(a*d-b*c))return true;
    if(nonzero(s*(sq(a)+sq(b))-I(4)*(I(3)-s)*(sq(c)+sq(d))))return true;
    return false;
}
static uint16_t words(const Geometry& G,I t,int chart,uint16_t input,int* stats){
    CS A[2],B[4],D[2],C[4],seed=compact(t,chart);
    turn(G,1,false,seed,A[0],A[1]);turn(G,0,true,seed,D[0],D[1]);
    for(int s=0;s<2;++s){
        turn(G,2,false,A[s],B[s],B[s+2]);turn(G,4,true,D[s],C[s],C[s+2]);
    }
    V N0=normal(G,0,seed), N1[2],N2[4],N4[2],N3[4];
    for(int i=0;i<2;++i){N1[i]=normal(G,1,A[i]);N4[i]=normal(G,4,D[i]);}
    for(int i=0;i<4;++i){N2[i]=normal(G,2,B[i]);N3[i]=normal(G,3,C[i]);}
    uint16_t remain=0;
    for(int w=0;w<16;++w)if(input&(1u<<w)){
        int l=w&3, r=w>>2;
        if(!B[l].viable||!C[r].viable){++stats[1];continue;}
        const auto& m=G.mat[3];
        I sum=0;
        I lp[]={1,B[l].c,B[l].s}, rp[]={1,C[r].c,C[r].s};
        for(int i=0;i<3;++i)for(int j=0;j<3;++j)sum=sum+lp[i]*rp[j]*m[i][j];
        if(nonzero(sum-gap[3])){++stats[2];continue;}
        V ns[5]={N0,N1[l&1],N2[l],N3[r],N4[r&1]};
        if(outside(G,ns)){++stats[3];continue;}
        remain|=1u<<w;
    }
    return remain;
}
// Rows are int32 [depth, ix, iy, it, fan, starter_chart, active_word_mask].
extern "C" void evaluate(int count,int32_t *rows,int32_t *stats){
    Geometry G;int oldD=-1,oldX=-1,oldY=-1,oldFan=-1;bool allowed=true;
    for(int i=0;i<count;++i){
        int32_t* v=rows+7*i;
        if(v[0]!=oldD||v[1]!=oldX||v[2]!=oldY||v[4]!=oldFan){
            oldD=v[0];oldX=v[1];oldY=v[2];oldFan=v[4];
            allowed=prepare(xy(v[1],v[0]),xy(v[2],v[0]),v[4],G);}
        if(!allowed){stats[0]+=__builtin_popcount(static_cast<unsigned>(v[6]));v[6]=0;}
        else v[6]=words(G,tc(v[3],v[0]),v[5],v[6],stats);
    }
}
extern "C" int pose_bounds(int depth,int ix,int iy,int it,int fan,int chart,int word,double *bounds){
    Geometry G;if(!prepare(xy(ix,depth),xy(iy,depth),fan,G))return -1;
    CS f[5],other;f[0]=compact(tc(it,depth),chart);
    auto transfer=[&](int eq,bool rev,CS u,int s){
        CS plus,minus;turn(G,eq,rev,u,plus,minus);return s?minus:plus;};
    f[1]=transfer(1,false,f[0],word&1);f[2]=transfer(2,false,f[1],word&2);
    f[4]=transfer(0,true,f[0],word&4);f[3]=transfer(4,true,f[4],word&8);
    for(int i=0;i<5;++i){
        if(!f[i].viable)return 0;
        bounds[4*i]=f[i].c.l;bounds[4*i+1]=f[i].c.h;bounds[4*i+2]=f[i].s.l;bounds[4*i+3]=f[i].s.h;}
    return 1;
}
