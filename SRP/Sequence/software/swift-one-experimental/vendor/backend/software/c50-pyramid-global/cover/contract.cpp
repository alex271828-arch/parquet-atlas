#include "native.cpp"

// Sharpen a rectangular enclosure of a point on the unit circle.
static bool circle_cut(CS& a){
    if(!a.viable)return false;
    auto tighten=[](I& x,I& y){
        I h=root(I(1)-sq(y));
        if(x.l>=0)x=cut(x,h);else if(x.h<=0)x=cut(x,-h);else x=cut(x,{-h.h,h.h});
    };
    tighten(a.c,a.s);tighten(a.s,a.c);
    return !empty(a.c)&&!empty(a.s);
}
static bool overlap(CS a,CS b){
    return a.viable&&b.viable&&!empty(cut(a.c,b.c))&&!empty(cut(a.s,b.s));
}
static bool restrict_angle(const Geometry& g,int eq,bool backwards,CS given,CS& target,int known_sign){
    CS a,b;turn(g,eq,backwards,given,a,b);
    bool p=known_sign!=1&&overlap(a,target),m=known_sign!=0&&overlap(b,target);
    if(!p&&!m)return false;
    if(p&&m){
        a.c={std::min(a.c.l,b.c.l),std::max(a.c.h,b.c.h)};
        a.s={std::min(a.s.l,b.s.l),std::max(a.s.h,b.s.h)};
    }else if(m)a=b;
    target.c=cut(target.c,a.c);target.s=cut(target.s,a.s);
    return circle_cut(target);
}
static bool hub_exclusion(const V& e,const V& p,const V& q){
    // Common unit vector z at distance one from e,p,q; |e|=|p-e|=|p-q|=1
    // is checked from the facet data in the driver.
    I a=I(1)-I(.5)*norm(p),b=I(1)-I(.5)*norm(q),c=.5,d=I(1)-I(.5)*norm(minus(e,q));
    I aa=I(3)-I(4)*(sq(a)-a*c+sq(c));
    I bb=I(3)-I(4)*(sq(b)-b*d+sq(d));
    I ab=I(1.5)-I(4)*(a*b+c*d)+I(2)*(a*d+b*c);
    return aa.h<0||bb.h<0||nonzero(aa*bb-sq(ab));
}
static bool signed_exterior(const Geometry& g,const CS *f){
    V X[4],normals[5];
    for(int i=0;i<5;++i)normals[i]=normal(g,i,f[i]);
    for(int k=0;k<4;++k){
        X[k]=g.bases[k];
        for(int i=0;i<5;++i)if(coeff[k][i+5].l!=0 || coeff[k][i+5].h!=0)
            X[k]=plus(X[k],scale(coeff[k][i+5],normals[i]));
    }
    V e=X[0],u=X[1],p=X[2],q=X[3];
    I s=cut(norm(p),{0,3});
    if(empty(s)||norm(minus(e,q)).l>3 || norm(q).l>4 || hub_exclusion(e,p,q))return true;
    I q2=cut(norm(q),{0,4}),k=(I(2)-phi)/I(2);
    I den=I(4)-s;
    V W=plus(scale(I(2)-s,e),p),n=cross(e,p);
    V foot=scale(I(1)/den,W);
    I lengths=root(s*(I(1)-s/I(4))),h=root((I(3)-s)/den);
    V nunit;for(int j=0;j<3;++j)nunit[j]=unit(n[j]/lengths);
    I beta=(I(1)-phi)/I(2);
    I dotcenter=beta/I(2),dotwidth=root(I(.75)*(I(1)-sq(beta)));
    I dotrange{(dotcenter-dotwidth).l,(dotcenter+dotwidth).h};
    for(int sign:{-1,1}){
        V z=plus(foot,scale(I(sign)*h,nunit));
        bool impossible=false;
        for(I& a:z){a=unit(a);if(empty(a))impossible=true;}
        if(impossible||nonzero(dot(z,q)-q2/I(2))||nonzero(norm(minus(z,q))-I(1)))continue;
        I zz=cut(dot(z,u),dotrange);
        if(empty(zz))continue;
        V y=minus(scale(k/(I(1)+zz),plus(z,u)),e);
        for(I& a:y){a=unit(a);if(empty(a))impossible=true;}
        if(impossible)continue;
        if(nonzero(dot(y,q)-(sq(phi)-I(1)+(I(1)-phi)*q2)/I(2)))continue;
        V d=plus(y,scale(phi,z));
        if(nonzero(norm(minus(d,q))-I(1)))continue;
        return false;
    }
    return true;
}
static uint16_t strengthen(const Geometry& G,I t,int chart,uint16_t mask,int* stats,int passes){
    CS fold0=compact(t,chart),L[2],LL[4],R[2],RR[4];
    turn(G,1,false,fold0,L[0],L[1]);turn(G,0,true,fold0,R[0],R[1]);
    for(int j=0;j<2;++j){turn(G,2,false,L[j],LL[j],LL[j+2]);turn(G,4,true,R[j],RR[j],RR[j+2]);}
    uint16_t result=0;
    for(int w=0;w<16;++w)if(mask&(1u<<w)){
        CS f[]={fold0,L[w&1],LL[w&3],RR[w>>2],R[(w>>2)&1]};
        bool ok=true;
        for(auto &angle:f)if(!circle_cut(angle))ok=false;
        if(!ok){++stats[1];continue;}
        if(signed_exterior(G,f)){++stats[3];continue;}
        for(int k=0;k<passes && ok;++k){
            // Start at the unused join, then move in the reverse tree order.
            constexpr int path[]={3,4,0,1,2,3};
            for(auto eq:path){
                int a=(eq+4)%5;
                int plus=eq==1?(w&1):eq==2?((w>>1)&1):-1;
                int minus=eq==0?((w>>2)&1):eq==4?((w>>3)&1):-1;
                if(!restrict_angle(G,eq,false,f[a],f[eq],plus)||
                   !restrict_angle(G,eq,true,f[eq],f[a],minus)){ok=false;break;}
            }
        }
        if(!ok){++stats[2];continue;}
        if(passes&&signed_exterior(G,f)){++stats[3];continue;}
        result|=1u<<w;
    }
    return result;
}
extern "C" void stronger(int count,int32_t* rows,int32_t* stats,int passes){
    Geometry G;int oldD=-1,oldX=-1,oldY=-1,oldFan=-1;bool allowed=true;
    for(int i=0;i<count;++i){
        int32_t* v=rows+7*i;
        if(v[0]!=oldD||v[1]!=oldX||v[2]!=oldY||v[4]!=oldFan){
            oldD=v[0];oldX=v[1];oldY=v[2];oldFan=v[4];
            allowed=prepare(xy(v[1],v[0]),xy(v[2],v[0]),v[4],G);}
        if(!allowed){stats[0]+=__builtin_popcount(static_cast<unsigned>(v[6]));v[6]=0;}
        else v[6]=strengthen(G,tc(v[3],v[0]),v[5],v[6],stats,passes);
    }
}
