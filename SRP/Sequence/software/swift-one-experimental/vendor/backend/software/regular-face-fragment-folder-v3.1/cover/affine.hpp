// First-order Taylor enclosure plus a rigorously bounded nonlinear remainder.
// Coefficients are derivatives at the center, avoiding interval-Jacobian dependency.
struct T: I{
 I center,dx,dy,rem;bool smooth;
 T():I{0,0},center(C(0)),dx(C(0)),dy(C(0)),rem(C(0)),smooth(true){}
 T(I v):I(v),center(v),dx(C(0)),dy(C(0)),rem(C(0)),smooth(true){}
 T(double l,double u):I{l,u},center(C(0)),dx(C(0)),dy(C(0)),rem(I{l,u}),smooth(false){}
 I val()const{return {l,u};}
};
T naturalT(I v){return T(v.l,v.u);}
I pert(T a){return a.dx*delta0+a.dy*delta1+a.rem;}
T make_taylor(I natural,I center,I dx,I dy,I rem){
 if(!finite(center)||!finite(dx)||!finite(dy)||!finite(rem))return naturalT(natural);
 I v=center+dx*delta0+dy*delta1+rem;
 if(!finite(v))return naturalT(natural);
 T t(v);t.center=center;t.dx=dx;t.dy=dy;t.rem=rem;
 if(finite(natural)){
  if(v.u<natural.l||v.l>natural.u)return naturalT(natural); // Never prune on a disagreement.
  t.l=max(v.l,natural.l);t.u=min(v.u,natural.u);
 }
 return t;
}
T operator+(T a,T b){
 I v=a.val()+b.val();
 if(!a.smooth||!b.smooth)return naturalT(v);
 return make_taylor(v,a.center+b.center,a.dx+b.dx,a.dy+b.dy,a.rem+b.rem);
}
T operator-(T a){
 if(!a.smooth)return naturalT(-a.val());
 return make_taylor(-a.val(),-a.center,-a.dx,-a.dy,-a.rem);
}
T operator-(T a,T b){return a+(-b);}
T operator*(T a,T b){
 I v=a.val()*b.val();
 if(!a.smooth||!b.smooth)return naturalT(v);
 return make_taylor(v,a.center*b.center,a.center*b.dx+a.dx*b.center,a.center*b.dy+a.dy*b.center,
           a.center*b.rem+b.center*a.rem+pert(a)*pert(b));
}
T invT(T a){
 I v=C(1)/a.val();
 if(!a.smooth||!finite(v)||!finite(a.center)||a.center.l<=0&&a.center.u>=0)return naturalT(v);
 I f=C(1)/a.center,df=-sq(f);
 return make_taylor(v,f,df*a.dx,df*a.dy,df*a.rem+sq(pert(a))*sq(f)*v);
}
T operator/(T a,T b){return a*invT(b);}
T sq(T a){
 I v=sq(a.val());if(!a.smooth)return naturalT(v);
 return make_taylor(v,sq(a.center),C(2)*a.center*a.dx,C(2)*a.center*a.dy,C(2)*a.center*a.rem+sq(pert(a)));
}
T rootI(T a){
 bad=false;I v=rootI(a.val());
 if(!a.smooth||a.l<=0||a.center.l<=0||!finite(v))return naturalT(v);
 bad=false;I z=rootI(a.center),df=C(.5)/z;
 return make_taylor(v,z,df*a.dx,df*a.dy,df*(a.rem-sq(pert(a))/sq(v+z)));
}
T varT(I box,int i){
 return make_taylor(box,C((box.l+box.u)*.5),C(i==0),C(i==1),C(0));
}
