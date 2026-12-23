// Global reflection preserves whether the two physical hinge sines have equal signs.
#include "software/c50-closure-search/contact/arms.cpp"
namespace relative_grid {
using namespace arm;
static std::vector<int32_t> signed_prefix;
extern "C" void install_signed_grid(int n,const int32_t* joined,const int32_t* groups){
    init_grid(n,joined);
    size_t size=size_t(8)*(n+1)*(n+1);
    signed_prefix.assign(groups,groups+size);
}
static bool present(I first,I second,int group){
    if(group<0)return foreign_open(first,second);
    size_t w=gridn+1;
    for(int c=0;c<4;c++){
        int x,X,y,Y;
        if(!pixels(first,c&1,x,X)||!pixels(second,c&2,y,Y))continue;
        const int32_t* p=signed_prefix.data()+(size_t(group)*4+c)*w*w;
        if(p[(X+1)*w+Y+1]-p[x*w+Y+1]-p[(X+1)*w+y]+p[x*w+y]>0)return true;
    }
    return false;
}
static unsigned apply(I t,I v,int ct,int cv,unsigned offered){
    Core b=first(independent(t,0),independent(v,1),ct,cv);
    I cs=(A(I(2)/I(3))*distance(b.A2,b.B6)-A(1)).range;
    Ray pivot=rays(neg(b.A2,b.E),neg(b.B6,b.E),half,half);
    if(pivot.state<0)return 0;
    if(!pivot.state)return present(cs,any,-1)?offered:0;
    unsigned kept=0;
    for(int j=0;j<2;j++){
        unsigned subset=offered&(j?0xaaaaaaaau:0x55555555u);
        if(!subset)continue;
        P u=sum(b.E,signray(pivot,j?1:-1));
        I oth=(distance(u,b.A8)-A(2)+A(be)).range/(root(I(3))*st);
        P normal=cp(neg(b.A2,u),neg(b.E,u));
        int first=strict_sign(dp(normal,neg(b.B6,u)));
        int second=strict_sign(dp(normal,neg(b.A8,u)));
        int group=first&&second?int(first==second):-1;
        if(present(cs,oth,group))kept|=subset;
    }
    return kept;
}
}
extern "C" void signed_grid_rows(int n,int d,unsigned* rows){
    for(int i=0;i<n;i++,rows+=5)rows[4]=relative_grid::apply(tc(rows[2],d),tc(rows[3],d),rows[0],rows[1],rows[4]);
}
