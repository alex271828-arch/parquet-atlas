// First-order form c+x*u+y*v+[-r,r], intersected with the natural range.
// u,v are the normalized offsets in a single angle rectangle. Incoming
// coefficients are binary64 numbers, hence exact reals for the next step.
// Round-to-nearest errors satisfy |fl(z)-z| <= 2^-52 |z| + 2^-1074.
// pad covers at most 32 roundings along any sum/product path below (including
// computing the nonnegative error bound itself). Use absolute term sums,
// never the magnitude of a cancelling expression. Nonfinite -> natural box.
inline double pad(double radius,double scale){
    return radius + (radius+scale)*0x1p-45 + 0x1p-990;
}
inline double mag(I a){ return max(abs(a.l),abs(a.h)); }
inline I rootI(I a){return ext(sqrt(max(0.,a.l)),sqrt(max(0.,a.h)));}
struct T {
    double c,x,y,r,l,h;
    T():T(0.){}
    T(double v):c(v),x(0),y(0),r(0),l(v),h(v){}
    T(I a):c(a.l),x(0),y(0),r(a.h==a.l?0:step_out(a.h-a.l,true)),l(a.l),h(a.h){
        if(!isfinite(r) || !isfinite(c)){c=0;r=inf;}
    }
    T(double a,double b):T(I(a,b)){}
    I box()const{return {l,h};}
    double delta()const{return abs(x)+abs(y)+r;}
    double size()const{return abs(c)+delta();}
    static T make(double c,double x,double y,double r,I natural){
        if(!isfinite(c) || !isfinite(x) || !isfinite(y) || !isfinite(r)
            || r>2*mag(natural)+1.e-15)return T(natural);
        T a;
        a.c=c;a.x=x;a.y=y;a.r=r;
        const double w=pad(a.delta(),0);
        I b=ext(c-w,c+w);
        a.l=max(natural.l,b.l);a.h=min(natural.h,b.h);
        if(a.l>a.h)return T(natural);
        return a;
    }
    static T form(I c,I x,I y,I r,I natural){
        double radius=mag(r)+(c.h-c.l)+(x.h-x.l)+(y.h-y.l);
        return make(c.l,x.l,y.l,pad(radius,0),natural);
    }
};
inline T operator+(T a,T b){
    return T::make(a.c+b.c,a.x+b.x,a.y+b.y,pad(a.r+b.r,a.size()+b.size()),a.box()+b.box());
}
inline T operator-(T a,T b){
    return T::make(a.c-b.c,a.x-b.x,a.y-b.y,pad(a.r+b.r,a.size()+b.size()),a.box()-b.box());
}
inline T operator*(T a,T b){
    double rem=abs(a.c)*b.r+abs(b.c)*a.r+a.delta()*b.delta();
    return T::make(a.c*b.c,a.c*b.x+b.c*a.x,a.c*b.y+b.c*a.y,pad(rem,a.size()*b.size()),a.box()*b.box());
}
inline T sq(T a){
    double rem=2*abs(a.c)*a.r+a.delta()*a.delta();
    return T::make(a.c*a.c,2*a.c*a.x,2*a.c*a.y,pad(rem,a.size()*a.size()),sq(a.box()));
}
// For division and square root certify the residual for the actual proposed
// linear coefficients. No accuracy assumption on a reciprocal or derivative.
inline double residual(double a, double b,double c){
    return mag(I(a)-I(b)*I(c));
}
inline T operator/(T a,T b){
    I natural=a.box()/b.box();
    if(!(b.c>0 && b.l>0))return T(natural);
    double c=a.c/b.c,x=(a.x-c*b.x)/b.c,y=(a.y-c*b.y)/b.c;
    double err=residual(a.c,c,b.c)+mag(I(a.x)-I(c)*I(b.x)-I(x)*I(b.c))
              +mag(I(a.y)-I(c)*I(b.y)-I(y)*I(b.c));
    double rem=a.r+abs(c)*b.r+(abs(x)+abs(y))*b.delta()+err;
    return T::make(c,x,y,step_out(pad(rem,0)/b.l,true),natural);
}
inline T root(T a){
    I natural=rootI(a.box());
    if(!(a.c>0))return T(natural);
    double c=sqrt(a.c),x=a.x/(2*c),y=a.y/(2*c);
    double lin=pad(abs(x)+abs(y),0);
    double den=(natural+I(c)-I(lin)).l;
    if(!(den>0) || !isfinite(2*c))return T(natural);
    double err=residual(a.c,c,c)+residual(a.x,2*c,x)+residual(a.y,2*c,y);
    double rem=a.r+lin*lin+err;
    return T::make(c,x,y,step_out(pad(rem,0)/den,true),natural);
}
inline bool apart(T a,T b){return apart(a.box(),b.box());}
