// Each expression encloses c + x*e1 + y*e2 + r for independent e1,e2 in [-1,1].
// Its natural interval is retained independently and intersected at every step.
I minusI(I x){ return {-x.h,-x.l}; }
double mag(I x){return max(abs(x.l),abs(x.h));}
I around(I x){double m=mag(x);return {-m,m};}
struct T {
  I c,x,y,r; double l,h;
  T():T(0.){}
  T(double v):c(v),x(0),y(0),r(0),l(v),h(v){}
  T(I a):c(a),x(0),y(0),r(0),l(a.l),h(a.h){}
  T(double a,double b):T(I(a,b)){}
  I box()const{return {l,h};}
  I lin()const{return around(x)+around(y);}
  I delta()const{return lin()+r;}
  static T form(I c,I x,I y,I r,I natural){
    T o;o.c=c;o.x=x;o.y=y;o.r=r;
    I full=c+o.delta();
    o.l=max(full.l,natural.l);o.h=min(full.h,natural.h);
    if(o.h<o.l)throw runtime_error("incompatible enclosures");
    if(mag(o.r)>2*mag(natural)+1.e-15 || !isfinite(mag(o.r)))return T(natural);
    return o;
  }
};
T operator+(T a,T b){return T::form(a.c+b.c,a.x+b.x,a.y+b.y,a.r+b.r,a.box()+b.box());}
T operator-(T a,T b){return T::form(a.c-b.c,a.x-b.x,a.y-b.y,a.r-b.r,a.box()-b.box());}
T operator*(T a,T b){
 I ra=a.c*b.r+b.c*a.r+a.delta()*b.delta();
 return T::form(a.c*b.c,a.c*b.x+b.c*a.x,a.c*b.y+b.c*a.y,ra,a.box()*b.box());
}
T sq(T a){
 I rr=(I(2)*a.c)*a.r+sq(a.delta());
 return T::form(sq(a.c),I(2)*a.c*a.x,I(2)*a.c*a.y,rr,sq(a.box()));
}
T operator/(T a,T b){
 I natural=a.box()/b.box();
 if(!(b.c.l>0 && b.l>0))return T(natural);
 I c=a.c/b.c, x=(a.x-c*b.x)/b.c,y=(a.y-c*b.y)/b.c;
 I r=(a.r-c*b.r-(around(x)+around(y))*b.delta())/b.box();
 return T::form(c,x,y,r,natural);
}
I rootI(I a){return ext(sqrt(max(0.,a.l)),sqrt(max(0.,a.h)));}
T root(T a){
 I natural=rootI(a.box());
 if(a.c.l<=0)return T(natural);
 I c=rootI(a.c),x=a.x/(I(2)*c),y=a.y/(I(2)*c);
 I lin=around(x)+around(y),denom=natural+c+lin;
 if(denom.l<=0)return T(natural);
 return T::form(c,x,y,(a.r-sq(lin))/denom,natural);
}
bool apart(T a,T b){return apart(a.box(),b.box());}
