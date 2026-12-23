// Degree-two bivariate Taylor polynomial on a full fold rectangle.
// Coefficients use unscaled coordinates relative to the rectangle midpoint.
struct Q: I {
 array<I,6> p{};I rem;bool smooth;
 Q():I{0,0},rem(C(0)),smooth(true){}
 Q(I v):I(v),rem(C(0)),smooth(true){p[0]=v;}
 Q(double l,double u):I{l,u},rem(I{l,u}),smooth(false){}
 I val()const{return {l,u};}
};
static array<array<I,5>,5> mono;
static const array<int,6> kx{0,1,0,2,1,0}, ky{0,0,1,0,1,2};
void prepare_monomials(){
 I xp[5]={C(1),delta0,sq(delta0),sq(delta0)*delta0,sq(sq(delta0))};
 I yp[5]={C(1),delta1,sq(delta1),sq(delta1)*delta1,sq(sq(delta1))};
 for(int i=0;i<=4;++i)for(int j=0;j+i<=4;++j)mono[i][j]=xp[i]*yp[j];
}
I poly(Q a){I v=a.p[0];for(int i=1;i<6;++i)v=v+a.p[i]*mono[kx[i]][ky[i]];return v;}
Q qmake(I nat,array<I,6> p,I rem){
 Q z;z.p=p;z.rem=rem;
 if(!finite(rem))return Q(nat.l,nat.u);
 I v=poly(z)+rem;if(!finite(v))return Q(nat.l,nat.u);
 I result=finite(nat)?I{max(nat.l,v.l),min(nat.u,v.u)}:v;
 if(!finite(result))return Q(nat.l,nat.u);z.l=result.l;z.u=result.u;return z;
}
Q operator+(Q a,Q b){
 I v=a.val()+b.val();if(!a.smooth||!b.smooth)return Q(v.l,v.u);
 array<I,6> p;for(int i=0;i<6;++i)p[i]=a.p[i]+b.p[i];
 return qmake(v,p,a.rem+b.rem);
}
Q operator-(Q a){
 if(!a.smooth)return Q(-a.u,-a.l);
 array<I,6> p;for(int i=0;i<6;++i)p[i]=-a.p[i];return qmake(-a.val(),p,-a.rem);
}
Q operator-(Q a,Q b){return a+(-b);}
Q operator*(Q a,Q b){
 I v=a.val()*b.val();if(!a.smooth||!b.smooth)return Q(v.l,v.u);
 array<I,6> p{};
 I tail=a.rem*b.val()+poly(a)*b.rem;
 for(int i=0;i<6;++i)for(int j=0;j<6;++j){
  int x=kx[i]+kx[j],y=ky[i]+ky[j];I k=a.p[i]*b.p[j];
  if(x+y>2)tail=tail+k*mono[x][y];
  else{int pos=x+y==0?0:x+y==1?(x==1?1:2):(x==2?3:x==1?4:5);p[pos]=p[pos]+k;}
 }
 return qmake(v,p,tail);
}
Q scaled(Q a,I k){
 I v=k*a.val();if(!a.smooth)return Q(v.l,v.u);
 array<I,6> p;for(int i=0;i<6;++i)p[i]=k*a.p[i];return qmake(v,p,k*a.rem);
}
Q qdelta(Q a){
 auto p=a.p;p[0]=C(0);
 return qmake(a.val()-a.p[0],p,a.rem);
}
Q qsquared(Q a){
 Q x=a*a;
 if(x.smooth)return qmake(sq(a.val()),x.p,x.rem);return x;
}
Q inverseQ(Q a){
 I val=C(1)/a.val();
 if(!a.smooth||!finite(val)||a.p[0].l<=0&&a.p[0].u>=0)return Q(val.l,val.u);
 I z=C(1)/a.p[0],z2=sq(z),z3=z*z2;Q u=qdelta(a);
 Q x=Q(z)+scaled(u,-z2)+scaled(qsquared(u),z3);
 I ur=u.val(),tail=-z3*(sq(ur)*ur)*val;
 return qmake(val,x.p,x.rem+tail);
}
Q operator/(Q a,Q b){return a*inverseQ(b);}
Q sq(Q a){return qsquared(a);}
Q rootI(Q a){
 bad=false;I val=rootI(a.val());
 if(!a.smooth||a.l<=0||a.p[0].l<=0||!finite(val))return Q(val.l,val.u);
 bad=false;I z=rootI(a.p[0]),b=C(.5)/z,c=-C(.125)/(a.p[0]*z);Q u=qdelta(a);
 Q x=Q(z)+scaled(u,b)+scaled(qsquared(u),c);
 double lo=min(a.l,a.p[0].l);
 bad=false;I denom=C(16)*sq(C(lo))*rootI(C(lo)),uval=u.val();
 I absU=C(max(abs(uval.l),abs(uval.u)));
 I tail=(sq(absU)*absU)/denom;
 return qmake(val,x.p,x.rem+I{-tail.u,tail.u});
}
Q varQ(I box,int i){
 Q x;x.p[0]=C((box.l+box.u)*.5);x.p[i+1]=C(1);
 return qmake(box,x.p,C(0));
}
