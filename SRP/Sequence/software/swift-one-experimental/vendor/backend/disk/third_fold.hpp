// The common edge points along z. The two other unit rays u,v have fixed
// projections b,c on z. A signed dihedral gives their remaining dot product
// and triple product, including its sign. All tests here are necessary.
static I transverse(const Move& a){
 return root((one-sq(a.beta))*(one-sq(a.gamma)));
}
static bool fold_tip(const Move& a,P u,P v,AC angle,P& z){
 I k=transverse(a);
 A measured=dp(u,v),g=A(a.beta*a.gamma)-A(k)*angle.c;
 if(!clip(measured,(A(1)-A(.5)*n2(neg(u,v))).range) ||
    !clip(measured,(A(.5)*n2(sum(u,v))-A(1)).range) ||
    !clip(g,measured.range))return false;
 A den=A(1)-square(g);
 if(!clip(den,n2(cp(u,v)).range))return false;
 if(den.range.l<=0){
   // A free azimuth is possible. The unit cube covers its entire circle.
   for(auto& coord:z)coord=A(any);
   return true;
 }
 P foot=plane_foot(u,v,a.beta,a.gamma,g,den);
 z=sum(foot,times(A(k)*angle.s/den,cp(u,v)));
 for(auto& coord:z)if(!clip(coord,any))return false;
 return true;
}
uint64_t fold_slab(int i,uint64_t mask,const Move& a,P u,P v,const A& measured,
                   int chart,int sign,I slab,int depth){
 if(!mask)return 0;
 if(!take())return mask;
 AC rotation=trig_a(auxiliary_parameter(slab),chart);
 P y;
 if(!fold_tip(a,u,v,rotation,y))return 0;
 p[a.t]=sum(p[a.a],times(A(a.radius),y));
 uint64_t rest=checks(a,p)?go(i+1,mask):0;
 if(rest){
   A wanted=A(a.beta*a.gamma)-A(transverse(a))*rotation.c;
   rest=conditioned(i,rest,measured,wanted,sign,A(0),true,rotation);
 }
 if(!rest || depth>=m.height_depth)return rest;
 double mid=(slab.l+slab.h)/2;
 if(!(slab.l<mid && mid<slab.h))return rest;
 uint64_t left=fold_slab(i,rest,a,u,v,measured,chart,sign,{slab.l,mid},depth+1);
 return left|fold_slab(i,rest&~left,a,u,v,measured,chart,sign,{mid,slab.h},depth+1);
}
uint64_t fold_cover(int i,uint64_t mask,const Move& a,P u,P v,int sign){
 A measured=dp(u,v);
 if(!clip(measured,(A(1)-A(.5)*n2(neg(u,v))).range) ||
    !clip(measured,(A(.5)*n2(sum(u,v))-A(1)).range))return 0;
 I k=transverse(a);
 if(k.l<=0)return mask;
 I cosine=cut((a.beta*a.gamma-measured.range)/k,any);
 if(empty(cosine))return 0;
 uint64_t rest=0;
 for(int chart=0;chart<2 && rest!=mask;chart++){
   I mag=cut(chart?-cosine:cosine,{0,1});
   if(empty(mag))continue;
   I t=cut(root((one-mag)/(one+mag)),{0,1});
   if(empty(t))continue;
   if(sign<0)t=-t;
   rest|=fold_slab(i,mask&~rest,a,u,v,measured,chart,sign,t,0);
 }
 return rest;
}
