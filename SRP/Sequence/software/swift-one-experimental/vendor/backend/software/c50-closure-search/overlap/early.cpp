#include "../mixed/endcircle/circle.cpp"
struct Arc {int d,i;unsigned w;};
extern "C" int try_circle(double l,double h,double v,double z,int ct,int cv,unsigned w,unsigned mode,int maxlevel,int maxnodes,int* count){
    std::vector<Arc> pending;*count=0;
    for(int ch=0;ch<2;ch++){
        pending={{0,0,w}};
        while(!pending.empty()){
            auto p=pending.back();pending.pop_back();
            auto mask=end_circle(l,h,v,z,ct,cv,p.d,p.i,ch,p.w,mode);++*count;
            if(!mask)continue;
            if(*count>=maxnodes || p.d==maxlevel)return 0;
            pending.push_back({p.d+1,2*p.i,mask});pending.push_back({p.d+1,2*p.i+1,mask});
        }
    }return 1;
}
