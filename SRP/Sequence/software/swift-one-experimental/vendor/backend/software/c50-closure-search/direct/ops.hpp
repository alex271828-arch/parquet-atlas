#include "../../c50-pyramid-global/cover/native.cpp"

struct Sphere { V foot,normal; I h; bool normalized=false; };
static bool positive(I a){return a.l>0;}
static I prescribed(I measured, I known){
    if(known.l<0)return measured;
    I out=cut(measured,known);
    if(empty(out))throw -1;
    return out;
}
static Sphere spheres(V a,V b,V c,I ra,I rb,I rc,I ab,I ac,I bc){
    auto one=[](I z){return z.l==1 && z.h==1;};
    if (!(one(ra)&&one(ab)&&one(ac))){
        if(one(rb)&&one(ab)&&one(bc))return spheres(b,c,a,rb,rc,ra,bc,ab,ac);
        if(one(rc)&&one(ac)&&one(bc))return spheres(c,a,b,rc,ra,rb,ac,bc,ab);
    }else{
        V U=minus(b,a),Vv=minus(c,a);I p=I(1)-rb*.5,q=I(1)-rc*.5;
        I W=root((I(1)-sq(p))*(I(1)-sq(q)));
        I z=p*q,R=cut(dot(U,Vv),{(z-W).l,(z+W).h});
        if(bc.l>=0)R=cut(R,I(1)-bc*.5);
        R=unit(R);if(empty(R))throw -1;
        I den=I(1)-sq(R);V n=cross(U,Vv);
        if(p.l==q.l && p.h==q.h && rb.l==rc.l && rb.h==rc.h){
            // Equal fixed target cosines: the supporting vectors can coincide.
            // In that case every normalized normal direction is retained.
            I H=I(1)-I(2)*sq(p)/(I(1)+R);
            if(H.h<0)throw -1;
            for(I &v:n){v=unit(v/root(den));if(empty(v))throw -1;}
            return {plus(a,scale(p/(I(1)+R),plus(U,Vv))),n,H,true};
        }
        I disc=sq(W)-sq(R-z);if(disc.h<0)throw -1;
        if(!positive(den))throw 0;
        V foot=plus(a,plus(scale((p-q*R)/den,U),scale((q-p*R)/den,Vv)));
        for(I &v:n){v=unit(v/root(den));if(empty(v))throw -1;}
        return {foot,n,disc/den,true};
    }
    V u=minus(b,a),v=minus(c,a),n=cross(u,v);
    I U=prescribed(norm(u),ab),V2=prescribed(norm(v),ac),uv=dot(u,v);
    if(bc.l>=0)uv=prescribed(uv,(U+V2-bc)*.5);
    I den=cut(norm(n),U*V2-sq(uv));
    if(empty(den)||den.h<0)throw -1;
    if(!positive(den))throw 0; // Every possible position stays open.
    I P=(ra+U-rb)*.5,Q=(ra+V2-rc)*.5;
    I hu=(P*V2-Q*uv)/den,hv=(Q*U-P*uv)/den;
    V offset=plus(scale(hu,u),scale(hv,v));
    I h=cut((ra-norm(offset))/den,(ra*den-(sq(P)*V2-I(2)*P*Q*uv+sq(Q)*U))/sq(den));
    if(empty(h)||h.h<0)throw -1;
    return {plus(a,offset),n,h};
}
static V point(Sphere s,int sign){return plus(s.foot,scale(sign*root(s.h),s.normal));}
static int edge_test(Sphere a,Sphere b,I target,int method){
    V delta=minus(a.foot,b.foot);I A=norm(delta)+a.h*(a.normalized?I(1):norm(a.normal))+b.h*(b.normalized?I(1):norm(b.normal))-target;
    I B=I(2)*dot(delta,a.normal),C=-I(2)*dot(delta,b.normal),D=-I(2)*dot(a.normal,b.normal);
    if(method&1){
        I E=sq(A)+a.h*sq(B)-b.h*(sq(C)+a.h*sq(D)),F=I(2)*(A*B-b.h*C*D);
        if(nonzero(sq(E)-a.h*sq(F)))return 1;
    }
    if(method&2){
        I p=root(a.h),q=root(b.h);bool possible=false;
        for(int s:{-1,1})for(int t:{-1,1}){
            I d=A+s*p*B+t*q*C+(s*t)*p*q*D;
            if(!nonzero(d))possible=true;
        }
        if(!possible)return 2;
    }
    return 0;
}
static int hub_test(V a,V b,V c,V d,I A,I B,I C,I D) {
    V u=minus(b,a),v=minus(c,a),w=minus(d,a);
    V X=cross(v,w),Y=cross(w,u),Z=cross(u,v);
    I det=dot(u,X);
    V p=plus(scale((norm(u)+A-B)*.5,X),plus(scale((norm(v)+A-C)*.5,Y),scale((norm(w)+A-D)*.5,Z)));
    return nonzero(norm(p)-A*sq(det))?3:0;
}
