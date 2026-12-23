extern "C" int lookup_stage(int,const void*,int);
namespace square_link{
using namespace arm;
struct Panel{P x,a,b,y;};
static Panel wing(P j,P u,P o,AC theta){
 P e=neg(u,j),f=neg(o,j),v=times(A(1)/A(st),neg(f,times(A(be),e)));
 P x=sum(times(A(.5),e),times(A(rt),sum(times(theta.c,v),times(theta.s,cp(e,v)))));
 A den=A(1)+dp(x,f);clip(den,{(one+half*be-rt*st).l,(one+half*be+rt*st).h});
 P y=neg(times(A(half+be)/den,sum(x,f)),e);
 return {sum(j,x),sum(j,sum(y,times(A(ph),x))),sum(j,sum(x,times(A(ph),y))),sum(j,y)};
}
static Ray hub(P o,P a,P b){return rays(neg(a,o),neg(b,o),half,half);}
static P tip(P o,const Ray& r,int s){return sum(o,signray(r,s?1:-1));}
static uint64_t wordmask(int n,int category){uint64_t w=0;for(int k=category;k<64;k+=1<<n)w|=uint64_t(1)<<k;return w;}
static int ids[20],nv;
static uint64_t keep(I t,I v,int ct,int cv,uint64_t w){
 std::vector<P> pts(nv);
 P o={0,0,0},j={1,0,0},k={A(be),A(st),0},u=sum(k,times(A(ph),j)),z=sum(j,times(A(ph),k));
 Panel L=wing(j,u,o,trig_a(independent(t,0),ct)), R=wing(k,z,o,trig_a(independent(v,1),cv));
 P initial[]={o,j,u,z,k,L.x,L.a,L.b,L.y,R.x,R.a,R.b,R.y};
 for(int i=0;i<13;i++)pts[ids[i]]=initial[i];
 if(!lookup_stage(0,pts.data(),nv))return 0;
 Ray h=hub(o,L.y,R.y);if(h.state<0)return 0;if(!h.state)return w;
 uint64_t kept=0;
 for(int ih=0;ih<2;ih++){
  uint64_t a=w&wordmask(1,ih);if(!a)continue;
  P H=tip(o,h,ih);pts[ids[13]]=H;if(!lookup_stage(1,pts.data(),nv))continue;
  Ray lf=hub(L.y,L.b,H),rt=hub(R.y,R.b,H);if(lf.state<0||rt.state<0)continue;if(!lf.state||!rt.state){kept|=a;continue;}
  for(int il=0;il<2;il++)for(int ir=0;ir<2;ir++){
   int br=ih+2*il+4*ir;uint64_t b=a&wordmask(3,br);if(!b)continue;
   P l=tip(L.y,lf,il),r=tip(R.y,rt,ir),S=sum(l,neg(r,H));
   pts[ids[14]]=l;pts[ids[15]]=S;pts[ids[16]]=r;
   if(!lookup_stage(2,pts.data(),nv))continue;
   Ray ll=hub(l,L.b,S),rr=hub(r,R.b,S);if(ll.state<0||rr.state<0)continue;if(!ll.state||!rr.state){kept|=b;continue;}
   for(int x=0;x<2;x++)for(int y=0;y<2;y++){
    int part=br+8*x+16*y;uint64_t c=b&wordmask(5,part);if(!c)continue;
    P p=tip(l,ll,x),q=tip(r,rr,y);pts[ids[17]]=p;pts[ids[18]]=q;
    if(!lookup_stage(3,pts.data(),nv))continue;
    Ray end=hub(S,p,q);if(end.state<0)continue;if(!end.state){kept|=c;continue;}
    for(int zz=0;zz<2;zz++){uint64_t d=c&(uint64_t(1)<<(part+32*zz));if(!d)continue;
     pts[ids[19]]=tip(S,end,zz);if(lookup_stage(4,pts.data(),nv))kept|=d;
    }
   }
  }
 }
 return kept;
}
}
extern "C" void square_map(int n,const int* roles){square_link::nv=n;std::copy(roles,roles+20,square_link::ids);}
extern "C" void square_lookup(int n,int dep,uint64_t* rows){
 for(int j=0;j<n;j++,rows+=5)rows[4]=square_link::keep(tc(rows[2],dep),tc(rows[3],dep),rows[0],rows[1],rows[4]);
}
