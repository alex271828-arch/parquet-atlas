// Conservative lookup in the occupied pixels of a second complete whole-body chart.
// The caller recognizes both distance formulas in the supplied face list.
#include <vector>
static int gridn=0;
static std::vector<int32_t> prefix;
static std::vector<I> cosbounds;
extern "C" void init_grid(int n,const int32_t *source){
    gridn=n;int w=n+1;
    prefix.assign(source,source+4*w*w);cosbounds.resize(w);
    for(int i=0;i<=n;i++){
        I x=I(i)/I(n);cosbounds[i]=(I(1)-sq(x))/(I(1)+sq(x));
    }
}
static bool pixels(I cos,int chart,int& left,int& right){
    if(chart)cos=-cos;
    cos=cut(cos,I(0,1));if(empty(cos))return false;
    int l=0,h=gridn;
    while(l<h){int m=(l+h)/2;if(cosbounds[m+1].l<=cos.h)h=m;else l=m+1;}
    left=l;l=-1;h=gridn-1;
    while(l<h){int m=(l+h+1)/2;if(cosbounds[m].h>=cos.l)l=m;else h=m-1;}
    right=l;return left<=right;
}
static bool foreign_open(I cos0,I cos1){
    if(!gridn)return true;
    int w=gridn+1;
    for(int c=0;c<4;c++){
        int x,X,y,Y;if(!pixels(cos0,c&1,x,X)||!pixels(cos1,c&2,y,Y))continue;
        const auto* f=prefix.data()+c*w*w;
        if(f[(X+1)*w+Y+1]-f[x*w+Y+1]-f[(X+1)*w+y]+f[x*w+y]>0)return true;
    }
    return false;
}
