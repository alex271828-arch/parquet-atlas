// Diagnose undecided Gram pivots without changing how their cells are covered.
#include "../contact/arms.cpp"
extern "C" void first_pivot(const uint32_t* row,int d,int* reason,double* distance_lo,double* distance_hi){
    using namespace arm;
    Core b=first(independent(tc(row[2],d),0),independent(tc(row[3],d),1),row[0],row[1]);
    Ray h=rays(neg(b.A2,b.E),neg(b.B6,b.E),half,half),z=rays(neg(b.B6,b.B19),neg(b.B26,b.B19),half,half);
    auto range=[&](int w,P A0,P A1,P center){
        A delta=distance(A0,A1);A dot=dp(neg(A0,center),neg(A1,center));
        I sep=cut(cut(delta.range,(A(2)-A(2)*dot).range),{0,4});
        distance_lo[w]=sep.l;distance_hi[w]=sep.h;
    };
    for(int w=0;w<32;w++){
        reason[w]=-1;if(!(row[4]&(1u<<w)) || h.state<0 || z.state<0)continue;
        reason[w]=0;
        if(!h.state){reason[w]=!z.state?3:1;range(w,b.A2,b.B6,b.E);continue;}
        if(!z.state){reason[w]=2;range(w,b.B6,b.B26,b.B19);continue;}
        P U=sum(b.E,signray(h,w&1?1:-1)),Q=sum(b.B19,signray(z,w&2?1:-1));
        Ray r=rays(neg(Q,b.B6),neg(U,b.B6),be,half);
        if(!r.state){reason[w]=4;range(w,Q,U,b.B6);continue;}
        if(r.state<0)continue;
        P R=sum(b.B6,signray(r,w&4?1:-1)),O=sum(R,times(A(ph),neg(Q,b.B6)));
        Ray e=rays(neg(O,Q),neg(b.B26,Q),half,half);
        if(!e.state){reason[w]=5;range(w,O,b.B26,Q);}
    }
}
