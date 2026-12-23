#include "hinge.cpp"
namespace mux {
using namespace mixed;
static unsigned apply(I t,I v,int c,int cv,int side,unsigned mask,int mode){
    Contact p=pose(independent(t,0),c);AC bv=trig_a(independent(v,1),cv);
    auto coeff=line(p,side);
    A a=A(be)+coeff[0]*(A(1)-bv.c)+coeff[1]*bv.s;
    if(!clip(a,{-.5,1}))return 0;
    A hh=sqrt_real((A(1)+A(2)*a)/A(3));
    I magnitude=cut(hh.range,{0,1});
    if(empty(magnitude))return mask; // An unsuitable enclosure is inconclusive.
    A orient=-coeff[0]*bv.s-coeff[1]*bv.c;unsigned kept=0;int bit=1<<side;
    for(int h=0;h<2;h++){
        unsigned old=mask&(side?(h?0xccccccccu:0x33333333u):(h?0xaaaaaaaau:0x55555555u));
        if(!old)continue;
        unsigned target=0;
        for(int b=0;b<2;b++){
            if((b==0&&orient.range.l>0)||(b==1&&orient.range.h<0))continue;
            target|=b==h?old:(b?old<<bit:old>>bit);
        }
        if(!target)continue;
        unsigned residual=mixed::check(t,h?magnitude:-magnitude,c,side,target,mode);
        if(residual){
            for(int j=0;j<32;j++)if(old&(1u<<j)){
                unsigned group=(1u<<(j&~bit))|(1u<<((j&~bit)|bit));if(group&residual)kept|=1u<<j;
            }
        }
    }
    return kept;
}
}
extern "C" void mixed_back(int n,int d,int side,int mode,unsigned* rows){
    for(int i=0;i<n;i++,rows+=5){
        I t=tc(rows[2],d),v=tc(rows[3],d);
        rows[4]=mux::apply(t,v,rows[0],rows[1],side,rows[4],mode);
    }
}
