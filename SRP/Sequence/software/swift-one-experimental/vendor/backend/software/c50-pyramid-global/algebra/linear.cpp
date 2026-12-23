// Affine enclosures over the two remaining parameters of a fixed fold slice.
#include "slice.cpp"
#include "grid.hpp"
static double magnitude(I x){return std::max(std::abs(x.l),std::abs(x.h));}
static I ball(double q){return {-q,q};}
struct A{
    I c,a,b,h,r,range;
    A(I x=I(0)):c(x),range(x){}
    A(double x):A(I(x)){}
    A(I C,I X,I Y,I H,I R,I bound):c(C),a(X),b(Y),h(H),r(R){
        I outer=C+ball(magnitude(X))+ball(magnitude(Y))+ball(magnitude(H))+R;
        range=cut(outer,bound);
        if(empty(range)){range=bound;c=bound;a=b=h=r=I(0);}
    }
};
static A independent(I domain,int axis){
    double c=(domain.l+domain.h)/2;
    I delta=domain-I(c);I half=magnitude(delta);
    return A(c,axis==0?half:I(0),axis==1?half:I(0),axis==2?half:I(0),0,domain);
}
static A operator+(const A& x,const A& y){return {x.c+y.c,x.a+y.a,x.b+y.b,x.h+y.h,x.r+y.r,x.range+y.range};}
static A operator-(const A& x){return {-x.c,-x.a,-x.b,-x.h,-x.r,-x.range};}
static A operator-(const A& x,const A& y){return x+(-y);}
static A operator*(const A& x,const A& y){
    I rem=x.c*y.r+y.c*x.r+(x.range-x.c)*(y.range-y.c);
    return {x.c*y.c,x.a*y.c+x.c*y.a,x.b*y.c+x.c*y.b,x.h*y.c+x.c*y.h,rem,x.range*y.range};
}
static A inverse(const A&x){
    I val=I(1)/x.range;
    if(!nonzero(x.c)||!nonzero(x.range))return A(val);
    I den=sq(x.c);I rem= (-x.r+sq(x.range-x.c)/x.range)/den;
    return {I(1)/x.c,-x.a/den,-x.b/den,-x.h/den,rem,val};
}
static A operator/(const A& x,const A& y){return x*inverse(y);}
static A square(const A& x){
    A out=x*x;out.range=cut(out.range,sq(x.range));return out;
}
static A sqrt_real(const A& x){
    I val=root(x.range);
    if(x.c.l<=0||x.range.l<=0)return A(val);
    I c=root(x.c),den=I(2)*c;
    I rem=(x.r-sq(x.range-x.c)/sq(val+c))/den;
    return {c,x.a/den,x.b/den,x.h/den,rem,val};
}
using W=std::array<A,3>;
static W addw(W a,W b){for(int i=0;i<3;i++)a[i]=a[i]+b[i];return a;}
static W subw(W a,W b){for(int i=0;i<3;i++)a[i]=a[i]-b[i];return a;}
static W sw(A k,W a){for(A& x:a)x=k*x;return a;}
static W cw(W a,W b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
static A dw(W a,W b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
static A nw(W a){return square(a[0])+square(a[1])+square(a[2]);}
struct AC {A c,s;};
static AC trig_a(A t,int chart){
    A d=A(1)+square(t),c=(A(1)-square(t))/d,s=A(2)*t/d;
    return {chart?-c:c,s};
}
static W spin(W opp,W axis,AC k){W v=subw(opp,sw(.5,axis));return subw(sw(.5,axis),addw(sw(k.c,v),sw(k.s,cw(axis,v))));}
// Two nonadjacent short great-circle arcs meet in their relative interiors
// when the rays have a dependence with opposite signs on the two arc pairs.
static bool proper_test=false;
extern "C" void proper_mode(){proper_test=true;}
static int strict_sign(const A& a){return a.range.l>0?1:a.range.h<0?-1:0;}
static bool arcs_cross(W a,W b,W c,W d){
    W n=cw(a,b),m=cw(c,d);
    int x=strict_sign(dw(b,m));
    return x && strict_sign(dw(a,m))==-x && strict_sign(dw(d,n))==-x && strict_sign(dw(c,n))==x;
}
static bool star_crosses(const W (&r)[5]){
    for(int j=0;j<5;j++)
        if(arcs_cross(r[j],r[(j+1)%5],r[(j+2)%5],r[(j+3)%5]))return true;
    return false;
}
struct Frame{W R[5],E[5],N[5],O[5];};
static int make_frame(AC l,AC m,int sign,Frame& f){
    auto* R=f.R;R[0]={A(1),A(0),A(0)};R[1]={A(.5),A(root(3)/I(2)),A(0)};
    R[2]=spin(R[0],R[1],l);R[4]=spin(R[1],R[0],m);
    A d=dw(R[2],R[4]);if(d.range.h<-.5)return -1;
    A den=A(1)-square(d),b=A(2)*(A(1)+d);
    if(den.range.l<=0||b.range.l<=0)return 0;
    A h=sqrt_real((A(1)+A(2)*d)/(b*den));
    R[3]=addw(sw(A(1)/b,addw(R[2],R[4])),sw(sign?-h:h,cw(R[2],R[4])));
    if(proper_test && star_crosses(f.R))return -1;
    for(int i=0;i<5;i++){int j=(i+1)%5;f.E[i]=subw(R[j],R[i]);f.N[i]=sw(A(invroot3),addw(R[j],R[i]));f.O[i]=sw(A(I(2)*invroot3),cw(R[j],R[i]));}
    return 1;
}
// Recover the near unit ray of a regular panel from its fixed sector and
// a prescribed angle to the corresponding ray of the preceding panel.
static int third(W prev,W axis,I k,I g,int sign,W& current){
    A r=dw(prev,axis);A d=A(1)-square(r);
    A disc=A((I(1)-sq(k))*(I(1)-sq(g)))-square(r-A(k*g));
    if(disc.range.h<0)return -1;
    if(d.range.l<=0)return 0;
    A b=(A(g)-A(k)*r)/d;
    A h=sqrt_real(disc)/d;
    current=addw(sw(A(k),axis),addw(sw(b,subw(prev,sw(r,axis))),sw(sign?-h:h,cw(prev,axis))));
    return 1;
}
static bool require_body=false;
extern "C" void body_mode(){require_body=true;}
// The Python recognizer verifies the complete alternating star, both existing
// pentagons and the exterior support bars before enabling this extra test.
// Diagnostic only. A nonzero code records the first unresolved geometric stage.
static int reason=0;
static bool alternate_contact=false;
extern "C" void use_contact_pivot(){alternate_contact=true;}
static bool body_possible(W E,W A0,W B,W pos5,W pos6,W pos8,W pos9,W pos10,W pos11,W pos12,W pos13,W r7,W r4,
                          W ee,W ff,W pp,W qq,A pp2,A qq2,A ph,A K,A cc,A ba) {
    A den=A(4)-pp2, hh=A(3)-pp2, dotq=dw(ee,pp);
    W n=cw(ee,pp),foot=sw(A(1)/den,addw(sw(A(2)-pp2,ee),pp));
    // At a zero of the Gram determinant there exists a unit tip. Choose two
    // defining rays at the known corner and retain both three-sphere lifts.
    A rp=dw(A0,E),d=A(1)-square(rp),g=A(gap[2]);
    if(d.range.l<=0){reason=6;return true;}
    A disc=A(1)-square(rp)-square(g)-square(cc)+A(2)*rp*g*cc;
    if(disc.range.h<0)return false;
    W u0=addw(sw((cc-g*rp)/d,E),sw((g-cc*rp)/d,A0));
    W v0=sw(sqrt_real(disc)/d,cw(E,A0));
    W off;
    if(alternate_contact){
        // A second pair of rows in the same four-row unit-ray system
        // remains independent even when the two support points coincide.
        A rhs=(square(ph)-A(1)+(A(1)-ph)*qq2)/A(2)+dw(ee,qq);
        W s=subw(sw(K,qq),sw(rhs,ff));
        A b=rhs-K*dw(qq,ff),a=dw(ee,s);
        W orth=subw(s,sw(a,ee)); A ds=nw(orth),height=b-a/A(2);
        if(ds.range.l<=0){reason=7;return true;}
        A rad=A(.75)*ds-square(height);
        if(rad.range.h<0)return false;
        foot=addw(sw(.5,ee),sw(height/ds,orth));
        off=sw(sqrt_real(rad)/ds,cw(ee,s));
    }else{
        if(pp2.range.l<=0||den.range.l<=0){reason=7;return true;}
        off=sw(A(2)*sqrt_real(hh/pp2)/den,n);
    }
    for(int zs:{-1,1}){
        W z=addw(foot,sw(zs,off));
        if(nonzero((dw(z,qq)-qq2/A(2)).range)||nonzero((dw(z,pp)-pp2/A(2)).range))continue;
        A zr=dw(z,ff),ratio=A(1)+zr;
        if(alternate_contact){
            I minratio=I(1)+I(.5)*cc.range-root(I(.75)*(I(1)-sq(cc.range)));
            ratio.range=cut(ratio.range,I(minratio.l,2));
            if(empty(ratio.range))continue;
        }
        if(ratio.range.l<=0){reason=8;return true;}
        W y=subw(sw(K/ratio,addw(z,ff)),ee);
        W pos26=addw(pos10,addw(y,sw(ph,z)));
        if(nonzero((nw(subw(pos26,pos11))-A(1)).range))continue;
        if(nw(subw(pos26,pos12)).range.l>3)continue;
        for(int ls:{-1,1}){
            W x=addw(u0,sw(ls,v0));
            if(nonzero((dw(x,B)-ba).range))continue;
            W pos14=addw(r7,x);
            // The true terminal regular pentagon has cyclic order
            // r4, r7, 14, 15, 16; at r4 the unit tip is x-2c E.
            W pos16=addw(r4,subw(x,sw(A(2)*cc,E)));
            if(nw(subw(pos16,pos9)).range.l>3||nw(subw(pos14,pos12)).range.l>3)continue;
            W e=subw(pos13,pos12),f=subw(pos11,pos12),
              q=subw(pos14,pos12),r=subw(pos26,pos12);
            A L=dw(e,r)+nw(r)/A(2);
            W w=subw(sw(K,r),sw(L,f)),de=cw(q,w),dp=cw(w,e),dw0=cw(e,q);
            W num=addw(sw(A(.5),de),addw(sw(nw(q)/A(2),dp),sw(L-K*dw(f,r),dw0)));
            A D=dw(e,de);
            if(nonzero((nw(num)-square(D)).range))continue;
            reason=pp2.range.h<1.e-6?9:10;
            return true;
        }
    }
    return false;
}
// Prefix counts for the other chart on the same region. Rows are indexed
// by both angle charts, both sine signs, and the forward transfer word.
static int pivn=0,forward_choice=0;
static std::vector<int32_t> pivot_index;
extern "C" void pivot_grid(int n,const int32_t *ps){pivn=n;pivot_index.assign(ps,ps+8*(n+1)*(n+1));}
static bool pixelrange(I cosine,I sine,int chart,int& lo,int& hi){
    if(chart)cosine=-cosine;
    cosine=cut(cosine,I(0,1));if(empty(cosine))return false;
    I t=cut(sine/(I(1)+cosine),any);if(empty(t))return false;
    // Cells touching an endpoint of the closed hinge box are retained.
    I bins=(t+I(1))*I(pivn*.5);lo=std::max(0,(int)std::ceil(bins.l)-1);hi=std::min(pivn-1,(int)std::floor(bins.h));
    return lo<=hi;
}
static bool match_pivot(const Frame& f,W at2,W v8){
    if(!pivn)return true;
    I x=dw(at2,f.N[4]).range/ss[4],s=dw(at2,f.O[4]).range/ss[4];
    I y=dw(v8,f.N[3]).range/ss[3],t=dw(v8,f.O[3]).range/ss[3];
    for(int c=0;c<4;c++){
        int l,h,j,k;if(!pixelrange(x,s,c>>1,l,h)||!pixelrange(y,t,c&1,j,k))continue;
        int w=pivn+1;const auto* p=pivot_index.data()+(4*forward_choice+c)*w*w;
        if(p[(h+1)*w+k+1]-p[l*w+k+1]-p[(h+1)*w+j]+p[l*w+j]>0)return true;
    }
    return false;
}
static int finish_tests(const Frame& f,W x0,W x3,W v5,W v13,W v8,W at2){
    if(!match_pivot(f,at2,v8))return 7;
    if(gridn){
        I X=nw(subw(f.R[4],addw(f.R[0],x0))).range;
        I Y=nw(subw(f.R[0],addw(f.R[4],v8))).range;
        if(!foreign_open(I(2)*X/I(3)-I(1),(Y-I(2)+cs[2])/(root(I(3))*ss[2])))return 6;
    }
    if(proper_test){
        W star0[5]={sw(-1,f.R[0]),sw(-1,f.E[4]),v5,x0,f.E[0]};
        W star1[5]={sw(-1,f.R[1]),sw(-1,f.E[0]),x3,v13,f.E[1]};
        W star4[5]={sw(-1,f.R[4]),sw(-1,f.E[3]),v8,at2,f.E[4]};
        if(star_crosses(star0)||star_crosses(star1)||star_crosses(star4))return 5;
    }
    // Specialized layout follows the face-list recognizer invariant, checked
    // independently in the caller against all seven 21-face incidences.
    W A0=subw(v13,sw(A(2)*A(cs[1]),f.E[1]));
    W B=subw(v8,sw(A(2)*A(cs[3]),sw(-1,f.E[3])));
    W E=f.E[2],n=cw(E,A0);
    A p=dw(E,A0),q=dw(E,B),r=dw(A0,B);
    A c= A(cs[2]),a= A(gap[2]),b=A(gap[3])+A(2)*c*q;
    // Schur complement of the leading 1 in Gram[E,A0,B,unknown].
    A u=A(1)-square(p),v=A(1)-square(q),w=A(1)-square(c);
    A h=r-p*q,j=a-p*c,k=b-q*c;
    A det=(u*v-square(h))*w+ A(2)*h*j*k-u*square(k)-v*square(j);
    if((u*v-square(h)).range.h<0||(u*w-square(j)).range.h<0||(v*w-square(k)).range.h<0||nonzero(det.range))return 2;
    W pos5=addw(f.R[0],v5),pos6=addw(f.R[0],x0),pos8=addw(f.R[4],v8),pos13=addw(f.R[1],v13);
    // Pentagons (5,2,8,9,10) and (13,3,6,11,12).
    W pos9=addw(pos5,sw(A(phi),subw(pos8,f.R[4])));
    W pos10=addw(pos8,sw(A(phi),subw(pos5,f.R[4])));
    W pos11=addw(pos13,sw(A(phi),subw(pos6,f.R[1])));
    W ee=subw(pos5,pos10),ff=subw(pos9,pos10),pp=subw(pos6,pos10),qq=subw(pos11,pos10);
    A pp2=nw(pp),qq2=nw(qq),ph=A(phi),K=(A(2)-ph)/A(2);
    if(pp2.range.l>3||pp2.range.h<=0)return 3;
    W W0=addw(sw(A(2)-pp2,ee),pp),N=cw(ee,pp);
    A L=(square(ph)-A(1)+(A(1)-ph)*qq2)/A(2)+dw(ee,qq);
    W S=subw(sw(K,qq),sw(L,ff));A V=L-K*dw(qq,ff);
    A A1=dw(qq,W0)-(A(4)-pp2)*qq2/A(2),A2=dw(S,W0)-(A(4)-pp2)*V;
    A B1=dw(qq,N),B2=dw(S,N);
    if(nonzero((A1*B2-A2*B1).range)||nonzero((pp2*(square(A1)+square(A2))-A(4)*(A(3)-pp2)*(square(B1)+square(B2))).range))return 3;
    if(require_body){
        W pos12=addw(pos6,sw(ph,subw(pos13,f.R[1])));
        if(!body_possible(E,A0,B,pos5,pos6,pos8,pos9,pos10,pos11,pos12,pos13,f.R[2],f.R[3],ee,ff,pp,qq,pp2,qq2,ph,K,c,b))return 4;
    }
    return 0;
}
static int pair_tests(const Frame& f,AC first,int word){
    forward_choice=word&1;
    W x0=addw(sw(A(cs[0]),f.E[0]),sw(A(ss[0]),addw(sw(first.c,f.N[0]),sw(first.s,f.O[0]))));
    W x3=subw(x0,sw(A(2)*A(cs[0]),f.E[0])); // tip of panel 0 at ray 3.
    if(gridn && !foreign_open(I(2)*nw(subw(f.R[4],addw(f.R[0],x0))).range/I(3)-I(1),any))return 6;
    W v5,v13,v8;
    int s=third(x0,sw(-1,f.E[4]),cs[4],gap[0],(word>>1)&1,v5);
    if(s!=1){reason=2;return s<0?1:0;}
    s=third(x3,f.E[1],cs[1],gap[1],word&1,v13);
    if(s!=1){reason=3;return s<0?1:0;}
    W at2=subw(v5,sw(A(2)*A(cs[4]),sw(-1,f.E[4])));
    s=third(at2,sw(-1,f.E[3]),cs[3],gap[4],(word>>2)&1,v8);
    if(s!=1){reason=4;return s<0?1:0;}
    return finish_tests(f,x0,x3,v5,v13,v8,at2);
}
extern "C" void centered_slice(int count,int32_t *rows,int* stats,double left_lo,double left_hi,int left_chart){
    AC l=trig_a(independent(I(left_lo,left_hi),2),left_chart);Frame f;
    int prevd=-1,previ=-1,prevc=-1,prevs=-1,ready=0;
    for(int j=0;j<count;j++){
        int* r=rows+j*7;int d=r[0],i=r[1],k=r[2],c=r[3],s=r[4];
        if(d!=prevd||i!=previ||c!=prevc||s!=prevs){
            ready=make_frame(l,trig_a(independent(tc(i,d),0),c),s,f);
            prevd=d;previ=i;prevc=c;prevs=s;
        }
        uint16_t mask=r[6],keep=0;
        if(ready<0){stats[0]+=__builtin_popcount((unsigned)mask);r[6]=0;continue;}
        if(!ready)continue;
        AC seed=trig_a(independent(tc(k,d),1),r[5]);
        for(int w=0;w<8;w++)if(mask&(1u<<w)){
            int status=pair_tests(f,seed,w);
            if(status)stats[status]++;else keep|=1<<w;
        }
        r[6]=keep;
    }
}

extern "C" void diagnose_slice(int count,int32_t *rows,int64_t *counters,double left_lo,double left_hi,int chart){
    AC l=trig_a(independent(I(left_lo,left_hi),2),chart);Frame f;
    int lastdepth=-1,lasti=-1,lastc=-1,lasts=-1,ready=0;
    for(int j=0;j<count;j++){
        int* r=rows+j*7;
        if(r[0]!=lastdepth||r[1]!=lasti||r[3]!=lastc||r[4]!=lasts){
            ready=make_frame(l,trig_a(independent(tc(r[1],r[0]),0),r[3]),r[4],f);
            lastdepth=r[0];lasti=r[1];lastc=r[3];lasts=r[4];
        }
        AC seed=trig_a(independent(tc(r[2],r[0]),1),r[5]);
        for(int k=0;k<8;k++)if(r[6]&(1<<k)){
            reason=0;
            int status=ready<0?1:ready==0?0:pair_tests(f,seed,k);
            counters[status?0:!ready?1:reason?reason:5]++;
        }
    }
}

static W leftray(const Frame& f,int i,AC t){
    return addw(sw(A(cs[i]),f.E[i]),sw(A(ss[i]),addw(sw(t.c,f.N[i]),sw(t.s,f.O[i]))));
}
// M and starter are confined to a rectangle. Treat both backward angles
// as free, including their exceptional circles. Each chooses both charts.
extern "C" void switch_pivot(int count,int32_t *rows,double *bounds,int *flags){
    Frame f;
    AC l=trig_a(independent(I(bounds[0],bounds[1]),2),flags[3]);
    AC m=trig_a(A(I(bounds[2],bounds[3])),flags[0]);
    AC seed=trig_a(A(I(bounds[4],bounds[5])),flags[2]);
    int ready=make_frame(l,m,flags[1],f);
    if(ready!=1){if(ready<0)for(int i=0;i<count;i++)rows[6*i+5]=0;return;}
    W x0=leftray(f,0,seed),x3=subw(x0,sw(A(2)*A(cs[0]),f.E[0]));
    if(gridn && !foreign_open(I(2)*nw(subw(f.R[4],addw(f.R[0],x0))).range/I(3)-I(1),any)){
        for(int i=0;i<count;i++)rows[6*i+5]=0;return;
    }
    W v13[2];int state[2];
    for(int s=0;s<2;s++)state[s]=third(x3,f.E[1],cs[1],gap[1],s,v13[s]);
    for(int j=0;j<count;j++){
        int* row=rows+6*j;int depth=row[0],i=row[1],k=row[2],mask=row[5];
        AC c4=trig_a(independent(tc(i,depth),0),row[3]),c3=trig_a(independent(tc(k,depth),1),row[4]);
        W at2=leftray(f,4,c4),v5=subw(at2,sw(A(2)*A(cs[4]),f.E[4]));
        W far8=leftray(f,3,c3),v8=subw(far8,sw(A(2)*A(cs[3]),f.E[3]));
        if(nonzero((dw(v5,x0)-A(gap[0])).range) || nonzero((dw(at2,v8)-A(gap[4])).range)){row[5]=0;continue;}
        for(int b=0;b<2;b++)if(mask&(1<<b)){
            if(state[b]<0 || (state[b]>0 && finish_tests(f,x0,x3,v5,v13[b],v8,at2)))mask&=~(1<<b);
        }
        row[5]=mask;
    }
}

// Another diagonal of the spherical pentagon. Give the new apex ray its
// full azimuth, reconstruct the previous last ray from its two unit dots,
// and retain both roots. Bound comparison to the source rectangle is only
// a necessary pruning step and never assumes an inverse chart exists.
extern "C" void apex_pivot(int count,int32_t *rows,double *bounds,int *flags){
    AC L=trig_a(independent(I(bounds[0],bounds[1]),2),flags[3]), M=trig_a(A(I(bounds[2],bounds[3])),flags[0]);
    AC T=trig_a(independent(I(bounds[4],bounds[5]),1),flags[2]);
    Frame f;W* R=f.R;R[0]={A(1),0,0};R[1]={.5,A(root(3)/I(2)),0};
    R[2]=spin(R[0],R[1],L);W specified=spin(R[1],R[0],M);
    for(int j=0;j<count;j++){
        int* row=rows+5*j;int dep=row[0],i=row[1],chart=row[2],sign=row[3];
        R[3]=spin(R[1],R[2],trig_a(independent(tc(i,dep),0),chart));
        A d=dw(R[3],R[0]);if(d.range.h<-.5){row[4]=0;continue;}
        A den=A(1)-square(d),b=A(2)*(A(1)+d);
        if(den.range.l<=0||b.range.l<=0)continue;
        A h=sqrt_real((A(1)+A(2)*d)/(b*den));W ort=cw(R[3],R[0]);
        R[4]=addw(sw(A(1)/b,addw(R[3],R[0])),sw(sign?-h:h,ort));
        bool disjoint=false;for(int k=0;k<3;k++)if(empty(cut(specified[k].range,R[4][k].range)))disjoint=true;
        A orient=dw(R[3],cw(R[2],R[4]));
        if(disjoint || (flags[1]?orient.range.l>0:orient.range.h<0) || (proper_test && star_crosses(f.R))){row[4]=0;continue;}
        for(int k=0;k<5;k++){int n=(k+1)%5;f.E[k]=subw(R[n],R[k]);f.N[k]=sw(A(invroot3),addw(R[n],R[k]));f.O[k]=sw(A(I(2)*invroot3),cw(R[n],R[k]));}
        int mask=row[4];for(int w=0;w<8;w++)if((mask&(1<<w)) && pair_tests(f,T,w))mask&=~(1<<w);
        row[4]=mask;
    }
}
