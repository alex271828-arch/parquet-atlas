Projection smooth_motion(Chart<I>& ordinary,Chart<J>& jet,I u,I bridge,const Cell& cell){
 auto [c2,s2]=ordinary.other(u,cell.iu);
 auto [ct,st]=ordinary.circle(bridge,cell.it);
 I x=ordinary.cs60*ordinary.cs108-ordinary.ss60*ordinary.ss108*c2;
 I y=ordinary.ss60*ordinary.cs108+ordinary.cs60*ordinary.ss108*c2;
 I z=-ordinary.ss108*s2;
 I d=x*ordinary.cs60+y*(ordinary.ss60*ct)+z*(ordinary.ss60*st);
 I rad=C(1)+C(2)*d;Projection all;all.empty=true;
 if(finite(rad)&&rad.u<0)return all;
 I height=rootI(rad);if(!finite(height))height={0,2};
 if(!(cell.word&1))height=-height;
 ordinary.bridge_c=jet.bridge_c=ct;ordinary.bridge_s=jet.bridge_s=st;
 const int splits=8;
 double bottom=height.l;
 for(int k=0;k<splits;k++){
  // Shared endpoints give a cover of the outward interval even if rounded.
  double top=k+1==splits?height.u:height.l+(height.u-height.l)*(k+1)/splits;
  I h{bottom,top};bottom=top;
  for(int mode:{-1,1}){
   ordinary.smooth_mode=jet.smooth_mode=mode;
   auto v=observe(ordinary,u,h,cell);if(v.empty)continue;
   bad=false;delta0=u-C((u.l+u.u)*.5);delta1=h-C((h.l+h.u)*.5);delta2=C(0);
   auto j=observe(jet,variable(u,0),variable(h,1),cell);if(j.empty)continue;
   I outgoing=intersect_i(v.bcos,j.bcos);if(outgoing.l>outgoing.u)continue;
   Motion m;bool ready=true;
   for(int i=0;i<3;i++)for(int t=0;t<4;t++){
    m.m[i][t]=intersect_i(v.f.m[i][t],j.f.m[i][t]);
    if(m.m[i][t].l>m.m[i][t].u)ready=false;
   }
   if(!ready)continue;
   if(all.empty){all.empty=false;all.f=m;all.bcos=outgoing;}
   else{
    all.bcos=union_i(all.bcos,outgoing);
    for(int i=0;i<3;i++)for(int t=0;t<4;t++)all.f.m[i][t]=union_i(all.f.m[i][t],m.m[i][t]);
   }
  }
 }
 return all;
}
