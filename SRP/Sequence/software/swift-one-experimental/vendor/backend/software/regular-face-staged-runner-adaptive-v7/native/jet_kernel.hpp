static I delta0=C(0),delta1=C(0),delta2=C(0);
struct J: I {
 I p,d0,d1,d2;bool smooth;
 J():I{0,0},p(C(0)),d0(C(0)),d1(C(0)),d2(C(0)),smooth(true){}
 J(I v):I(v),p(v),d0(C(0)),d1(C(0)),d2(C(0)),smooth(true){}
 J(double lo,double hi):I{lo,hi},p(I{lo,hi}),d0(C(0)),d1(C(0)),d2(C(0)),smooth(false){}
 static J natural(I v){J r(v);r.smooth=false;return r;}
 I value()const{return {l,u};}
};
J build(I v,I p,I d0,I d1,I d2,bool smooth){
 J r(v);r.p=p;r.d0=d0;r.d1=d1;r.d2=d2;r.smooth=smooth;
 if(!finite(v)||!finite(p)){bad=true;return J::natural(whole());}
 if(smooth){
  if(!finite(d0)||!finite(d1)||!finite(d2)){bad=true;return J::natural(whole());}
  I centred=p+d0*delta0+d1*delta1+d2*delta2;
  if(!finite(centred)){bad=true;return J::natural(whole());}
  I intersection=checked(max(v.l,centred.l),min(v.u,centred.u));
  r.l=intersection.l;r.u=intersection.u;
 }return r;
}
J operator+(J a,J b){I v=a.value()+b.value();if(!a.smooth||!b.smooth)return J::natural(v);return build(v,a.p+b.p,a.d0+b.d0,a.d1+b.d1,a.d2+b.d2,true);}
J operator-(J a){if(!a.smooth)return J::natural(-a.value());return build(-a.value(),-a.p,-a.d0,-a.d1,-a.d2,true);}
J operator-(J a,J b){return a+(-b);}
J operator*(J a,J b){I v=a.value()*b.value();if(!a.smooth||!b.smooth)return J::natural(v);return build(v,a.p*b.p,a.d0*b.value()+a.value()*b.d0,a.d1*b.value()+a.value()*b.d1,a.d2*b.value()+a.value()*b.d2,true);}
J inverse(J a){I v=C(1)/a.value();if(!a.smooth)return J::natural(v);I d=sq(a.value());return build(v,C(1)/a.p,-a.d0/d,-a.d1/d,-a.d2/d,true);}
J operator/(J a,J b){return a*inverse(b);}
J operator+(J a,I b){return a+J(b);}J operator+(I a,J b){return J(a)+b;}
J operator-(J a,I b){return a-J(b);}J operator-(I a,J b){return J(a)-b;}
J operator*(J a,I b){return a*J(b);}J operator*(I a,J b){return J(a)*b;}
J operator/(J a,I b){return a/J(b);}J operator/(I a,J b){return J(a)/b;}
J sq(J a){I v=sq(a.value());if(!a.smooth)return J::natural(v);return build(v,sq(a.p),C(2)*a.value()*a.d0,C(2)*a.value()*a.d1,C(2)*a.value()*a.d2,true);}
J rootI(J a){
 I v=rootI(a.value());
 if(!a.smooth||a.l<=0)return J::natural(v);
 I midpoint=rootI(a.p);if(bad)return J::natural(whole());
 return build(v,midpoint,a.d0/(C(2)*v),a.d1/(C(2)*v),a.d2/(C(2)*v),true);
}
bool finite(J a){return finite(a.value());}
J clipped(J a,I bound){I v=checked(max(a.l,bound.l),min(a.u,bound.u));if(!a.smooth)return J::natural(v);return build(v,a.p,a.d0,a.d1,a.d2,true);}
I intersect_same(I a,I b){return checked(max(a.l,b.l),min(a.u,b.u));}
J intersect_same(J a,J b){
 I v=intersect_same(a.value(),b.value());if(!a.smooth||!b.smooth)return J::natural(v);
 return build(v,intersect_same(a.p,b.p),intersect_same(a.d0,b.d0),intersect_same(a.d1,b.d1),intersect_same(a.d2,b.d2),true);
}
J variable(I box,int which){double mid=(box.l+box.u)/2;return build(box,C(mid),C(which==0),C(which==1),C(which==2),true);}
