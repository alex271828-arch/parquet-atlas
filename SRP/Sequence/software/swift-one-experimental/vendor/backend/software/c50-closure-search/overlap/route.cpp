// Discover the parts requiring the free azimuth directly from the first
// unsuitable trilateration, before considering any secondary clusters.
#include "../contact/arms.cpp"
extern "C" void route_rows(uint32_t* rows,int n,int depth,double tolerance){
    using namespace arm;
    for(int i=0;i<n;i++){
        uint32_t* row=rows+5*i;
        Core b=first(independent(tc(row[2],depth),0),independent(tc(row[3],depth),1),row[0],row[1]);
        Ray h=rays(neg(b.A2,b.E),neg(b.B6,b.E),half,half),z=rays(neg(b.B6,b.B19),neg(b.B26,b.B19),half,half);
        uint32_t flags=0;
        if(h.state==1&&z.state==1)for(int u=0;u<2;u++)for(int q=0;q<2;q++){
            uint32_t pair=row[4]&(0x11111111u<<(u+2*q));if(!pair)continue;
            P U=sum(b.E,signray(h,u?1:-1)),Q=sum(b.B19,signray(z,q?1:-1));
            Ray r=rays(neg(Q,b.B6),neg(U,b.B6),be,half);
            if(r.state==1)for(int k=0;k<2;k++){
                uint32_t part=pair&(0x01010101u<<(u+2*q+4*k));if(!part)continue;
                P R=sum(b.B6,signray(r,k?1:-1));
                Ray m=rays(neg(b.A2,U),neg(R,U),half,half);
                if(!m.state || distance(b.A2,R).range.h<=tolerance)flags|=part;
            }
        }row[4]=flags;
    }
}
