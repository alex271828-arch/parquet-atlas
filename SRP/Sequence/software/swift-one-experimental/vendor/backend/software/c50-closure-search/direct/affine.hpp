// Uses the project's outward affine, triple-vector and compact-circle primitives.
#include "../../c50-pyramid-global/algebra/linear.cpp"
struct Tip {W foot,normal;A h;};
static A clip(A v,I constraint){
    v.range=cut(v.range,constraint);
    if(empty(v.range))throw -1;
    return v;
}
static Tip aspheres(W X,W Y,W Z,I rx,I ry,I rz,I xy,I xz,I yz){
    auto one=[](I a){return a.l==1 && a.h==1;};
    if(!(one(rx)&&one(xy)&&one(xz))){
        if(one(ry)&&one(xy)&&one(yz))return aspheres(Y,Z,X,ry,rz,rx,yz,xy,xz);
        if(one(rz)&&one(xz)&&one(yz))return aspheres(Z,X,Y,rz,rx,ry,xz,yz,xy);
        throw 0; // Primitive only claims a contradiction for unit-centered throats.
    }
    W u=subw(Y,X),v=subw(Z,X),n=cw(u,v);
    I p=I(1)-ry*.5,q=I(1)-rz*.5;
    I rad=root((I(1)-sq(p))*(I(1)-sq(q))),z0=p*q;
    A z=clip(dw(u,v),cut(any,{(z0-rad).l,(z0+rad).h}));
    if(yz.l>=0)z=clip(z,I(1)-yz*.5);
    A den=A(1)-square(z);
    if(den.range.h<0)throw -1;
    for(A& x:n)x=den.range.l>0?clip(x/sqrt_real(den),any):A(any);
    if(ry.l==rz.l && ry.h==rz.h){
        A h=A(1)-A(I(2)*sq(p))/(A(1)+z);
        if(h.range.h<0)throw -1;
        return {addw(X,sw(A(p)/(A(1)+z),addw(u,v))),n,h};
    }
    A disc=A(sq(rad))-square(z-A(z0));if(disc.range.h<0)throw -1;
    if(den.range.l<=0)throw 0;
    return {addw(X,addw(sw((A(p)-A(q)*z)/den,u),sw((A(q)-A(p)*z)/den,v))),n,disc/den};
}
static W apoint(Tip t,int sign){return addw(t.foot,sw(A(sign)*sqrt_real(t.h),t.normal));}
static int aedge(Tip a,Tip b,I target,int method){
    W delta=subw(a.foot,b.foot);
    A k=nw(delta)+a.h+b.h-A(target),u=A(2)*dw(delta,a.normal),v=A(-2)*dw(delta,b.normal),z=A(-2)*dw(a.normal,b.normal);
    if(method&1){
        A E=square(k)+a.h*square(u)-b.h*(square(v)+a.h*square(z)),F=A(2)*(k*u-b.h*v*z);
        if(nonzero((square(E)-a.h*square(F)).range))return 1;
    }
    if(method&2){
        A h=sqrt_real(a.h),l=sqrt_real(b.h);bool poss=false;
        for(int i:{-1,1})for(int j:{-1,1})
            if(!nonzero((k+A(i)*h*u+A(j)*l*v+A(i*j)*h*l*z).range))poss=true;
        if(!poss)return 2;
    }
    return 0;
}
static int ahub(W a,W b,W c,W d,I r,I s,I t,I m){
    W u=subw(b,a),v=subw(c,a),w=subw(d,a);
    W x=cw(v,w),y=cw(w,u),z=cw(u,v);
    W H=addw(sw(A(.5)*(nw(u)+A(r-s)),x),addw(sw(A(.5)*(nw(v)+A(r-t)),y),sw(A(.5)*(nw(w)+A(r-m)),z)));
    return nonzero((nw(H)-A(r)*square(dw(u,x))).range)?3:0;
}
