// Reuse the same basic outward operations, regular-panel coefficients, and
// exterior tests as the global pyramid cover. Their source digests are pinned.
#include "../cover/contract.cpp"

static bool normalize(V& p){
    for(auto& a:p){a=unit(a);if(empty(a))return false;}
    return true;
}
static V rotated(V opposite,V axis,CS t){
    V w=minus(opposite,scale(I(.5),axis));
    return minus(scale(.5,axis),plus(scale(t.c,w),scale(t.s,cross(axis,w))));
}
static bool fan_adj(CS L,CS H,int sign,Geometry& g){
    V* R=g.rays;
    R[0]={1,0,0};R[1]={.5,root(3)/I(2),0};
    R[2]=rotated(R[0],R[1],L);
    R[4]=rotated(R[1],R[0],H);
    I z=cut(dot(R[2],R[4]),{-.5,1});
    if(empty(z))return false;
    V n=cross(R[2],R[4]);I den=root(I(1)-sq(z));
    V unitn;
    for(int j=0;j<3;++j)unitn[j]=unit(n[j]/den);
    I h=root((I(1)+I(2)*z)/(I(2)*(I(1)+z)));
    R[3]=plus(scale(I(.5)/(I(1)+z),plus(R[2],R[4])),scale(sign?-h:h,unitn));
    for(int j=0;j<5;++j)if(!normalize(R[j]))return false;
    for(int i=0;i<5;i++){
        int before=(i+4)%5,j=(i+1)%5;
        I z=cut(dot(R[before],R[j]),{-.5,1});
        if(i==0)z=cut(z,(I(1)-I(3)*H.c)/I(4));
        if(i==1)z=cut(z,(I(1)-I(3)*L.c)/I(4));
        if(empty(z))return false;
        I h=root((I(1)-z)*(I(.5)+z));
        I T=cut(dot(R[before],cross(R[i],R[j])),{-h.h,h.h});
        if(T.l>0)T=cut(T,h);else if(T.h<0)T=cut(T,-h);
        if(empty(T))return false;
        M A{{{{-z,(I(1)-z)*invroot3,I(2)*T*invroot3}},
             {{(z-I(1))*invroot3,(I(2)+z)/I(3),-I(2)*T/I(3)}},
             {{-I(2)*T*invroot3,-I(2)*T/I(3),(I(1)-I(4)*z)/I(3)}}}};
        for(int r=0;r<3;r++)for(int s=0;s<3;s++)g.mat[i][r][s]=A[r][s]*(r?ss[before]:-cs[before])*(s?ss[i]:cs[i]);
        g.b[i]=scale(invroot3,plus(R[i],R[j]));
        g.w[i]=scale(I(2)*invroot3,cross(R[j],R[i]));
    }
    for(int k=0;k<4;k++){
        V base{};for(int i=0;i<5;i++)if(nonzero(coeff[k][i])||coeff[k][i].l!=0||coeff[k][i].h!=0)
            base=plus(base,scale(coeff[k][i],R[i]));
        g.bases[k]=base;
    }
    return true;
}
// Nonparallel: solve the 2x2 linear system for the remaining circle angle.
// Without division this same equation remains necessary at parallel supports.
static bool impossible_last(const Geometry& g,CS previous,CS next){
    I b[3],v[3];
    for(int j=0;j<3;j++){
        b[j]=g.mat[2][0][j]+previous.c*g.mat[2][1][j]+previous.s*g.mat[2][2][j];
        v[j]=g.mat[3][j][0]+next.c*g.mat[3][j][1]+next.s*g.mat[3][j][2];
    }
    I d=gap[2]-b[0],r=gap[3]-v[0];
    if((sq(b[1])+sq(b[2])-sq(d)).h<0||(sq(v[1])+sq(v[2])-sq(r)).h<0)return true;
    I det=b[1]*v[2]-b[2]*v[1],x=d*v[2]-r*b[2],y=b[1]*r-v[1]*d;
    if(nonzero(sq(x)+sq(y)-sq(det)))return true;
    if(nonzero(det)){
        I co=cut(x/det,any),si=cut(y/det,any);if(empty(co)||empty(si))return true;
        if(nonzero(sq(co)+sq(si)-I(1)))return true;
    }
    return false;
}
static unsigned short three_words(const Geometry& g,CS seed,unsigned short mask,int* stat){
    CS A[2],D[2],C[4];
    turn(g,1,false,seed,A[0],A[1]);turn(g,0,true,seed,D[0],D[1]);
    for(int j=0;j<2;j++)turn(g,4,true,D[j],C[j],C[j+2]);
    uint16_t kept=0;
    for(int w=0;w<8;w++)if(mask&(1u<<w)){
        CS angles[]={seed,A[w&1],CS{any,any,true},C[w>>1],D[(w>>1)&1]};
        if(!circle_cut(angles[0])||!circle_cut(angles[1])||!circle_cut(angles[3])||!circle_cut(angles[4])){++stat[1];continue;}
        if(impossible_last(g,angles[1],angles[3])){++stat[2];continue;}
        V ns[5];for(int j=0;j<5;j++)ns[j]=normal(g,j,angles[j]);
        if(outside(g,ns)||signed_exterior(g,angles)){++stat[3];continue;}
        kept|=1u<<w;
    }
    return kept;
}
extern "C" void adjacent_slice(int count,int32_t *rows,int* stats,double left_lo,double left_hi,int chart){
    CS L=compact({left_lo,left_hi},chart);Geometry G;
    int d0=-1,i0=-1,c0=-1,s0=-1;bool feasible=true;
    for(int n=0;n<count;n++){
        int *r=rows+7*n;int d=r[0],i=r[1],j=r[2],c=r[3],s=r[4],tc0=r[5];
        if(d!=d0||i!=i0||c!=c0||s!=s0){
            feasible=fan_adj(L,compact(tc(i,d),c),s,G);d0=d;i0=i;c0=c;s0=s;
        }
        if(!feasible){stats[0]+=__builtin_popcount((unsigned)r[6]);r[6]=0;}
        else r[6]=three_words(G,compact(tc(j,d),tc0),r[6],stats);
    }
}
