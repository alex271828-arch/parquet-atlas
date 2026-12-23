#define SRP_MAPPED_CHART
#include "kernel.cpp"
extern "C" void target_grid(const uint64_t* rows,int n,int depth){
 fp::target.build(rows,n,depth);fp::sign_sites.clear();fp::sign_arrival.clear();fp::port_active=1;
}
extern "C" void target_angle(int j,int type,int a,int b,int l,int r,int stage,const double* s){
 fp::maps[j]={a,b,l,r,type,{s[0],s[1]},{s[2],s[3]},{s[4],s[5]},{s[6],s[7]},1};
 fp::angles_stage[j]=stage;fp::port_stage=std::max(fp::angles_stage[0],fp::angles_stage[1]);
}
extern "C" void target_sign(int a,int b,int c,int t,int stage){
 fp::sign_sites.push_back({a,b,c,t});fp::sign_arrival.push_back(stage);
}
extern "C" int lookup_stage(int step,const void* xyz,int n){
 const arm::P* p=static_cast<const arm::P*>(xyz);fp::Pos pts(p,p+n);return fp::port_pass(step,pts);
}

#include "square_source.cpp"
