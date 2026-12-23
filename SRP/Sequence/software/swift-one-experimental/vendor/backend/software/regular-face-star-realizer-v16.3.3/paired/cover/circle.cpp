// Change the pivot in the collision neighborhood: allow 29 all positions on
// the circle cut by its two unit spheres about 13 and 12. The third distance
// (to 22) is checked independently. This is valid even if the two rays to
// 12 and 22 coincide.
#define main compiled_square_cover_main
#include "square.cpp"
#undef main
static I seedbox,seedbox_y;
static uint32_t angular(I z,int chart,uint32_t words) {
    using P=V<I>;bool spoiled=false;
    bad=false;free_height=false;split_step=-1;
    P start={C(0),C(0),C(0)},left={C(1),C(0),C(0)},middle={C(1)-c108,s108,C(0)};
    P right=start+phi*(middle-left),end=left+phi*(right-middle);
    P wing_l=unit_tip(start,left,seedbox),wing_r=unit_tip(right,end,seedbox_y,FOLD_Y_SIGN);
    P ray_l=left+half_turn(start-left,wing_l-left,middle-left),ray_r=right+half_turn(end-right,middle-right,wing_r-right);
    P outer_l=ray_l+phi*(wing_l-left),inner_l=wing_l+phi*(ray_l-left),outer_r=wing_r+phi*(ray_r-right);
    P mid=C(.5)*(middle+ray_l),off=left-mid;
    I den=C(1)+sq(z),cosine=C(chart? -1:1)*(C(1)-sq(z))/den,sine=C(2)*z/den;
    P X=mid+cosine*off+sine*cross(ray_l-middle,off);
    if(bad){bad=false;return words;}
    if(missed(norm(X-ray_r),C(1)))return 0;
    P Y[2],Z[2],vt[2],last[2];
    bool a=lift(ray_l,inner_l,X,Y,1),b=lift(ray_r,outer_r,X,Z,2);
    if(bad){bad=false;return words;}if(!a||!b)return 0;
    uint32_t keep=0;
    for(int j=0;j<2;++j)for(int k=0;k<2;++k){
        auto wb=words & bits[1][j] & bits[2][k];if(!wb)continue;
        I F=norm(Y[j]-Z[k])-sq(phi);
        if(bad){bad=false;keep|=wb;continue;}if(missed(F,C(0)))continue;
        P junction=Z[k]+phi*(Y[j]-X),neighbor=Y[j]+phi*(Z[k]-X);
        bool ok=lift(Y[j],inner_l,junction,vt,3);
        if(bad){bad=false;keep|=wb;continue;}if(!ok)continue;
        for(int l=0;l<2;++l){
            auto wa=wb&bits[3][l];if(!wa)continue;
            P tip=junction+terminal_transfer(Y[j]-junction,vt[l]-junction,neighbor-junction);
            P rim=tip+phi*(vt[l]-junction);
            bool ok2=lift(inner_l,outer_l,vt[l],last,4);
            if(bad){bad=false;keep|=wa;continue;}if(!ok2)continue;
            for(int m=0;m<2;++m){
                I G=norm(last[m]-rim)-C(1);auto q=wa&bits[4][m];
                if(bad){bad=false;keep|=q;continue;}
                if(!missed(G,C(0)))keep|=q;
            }
        }
    }
    return keep;
}
int main(int argc,char**argv){
 if(argc!=4){cerr<<"usage: circle compact-frontier max-angular-depth out-prefix\n";return 2;}
 int depth=stoi(argv[2]);if(depth>52||depth<1)return 2;
 string prefix=argv[3];ofstream f(prefix+".open");if(!f)return 6;
 phi=(C(1)+rootI(C(5)))/C(2);s60=rootI(C(3))/C(2);
 c108=(C(1)-phi)/C(2);s108=rootI(C(1)-sq(c108));if(bad)return 3;
 for(int j=0;j<5;++j)for(int m=0;m<2;++m)bits[j][m]=group(j,m);
 ifstream in(argv[1]);Box b;bool found=false;int cells=0;
 while(in>>b.level>>b.x>>b.y>>b.masks){
     I x=interval(b.x,b.level),y=interval(b.y,b.level);
     if(!found){seedbox=x;seedbox_y=y;found=true;}
     else{seedbox={min(x.l,seedbox.l),max(x.u,seedbox.u)};
          seedbox_y={min(y.l,seedbox_y.l),max(y.u,seedbox_y.u)};}
     ++cells;
 }
 if(!found||!in.eof())return 4;
 struct T{double lo,hi;int depth;uint32_t w;};
 long long visits=0,open=0,excluded=0;double unresolved=0;int maxd=0;
 auto start=chrono::steady_clock::now();
 for(int chart=0;chart<2;++chart){
   vector<T> todo={{-1,1,0,full}};
   while(!todo.empty()){
      T q=todo.back();todo.pop_back();++visits;maxd=max(maxd,q.depth);
      uint32_t w=angular({q.lo,q.hi},chart,q.w);
      if(!w){++excluded;continue;}if(q.depth>=depth){++open;unresolved+=q.hi-q.lo;
        f<<setprecision(17)<<chart<<' '<<q.lo<<' '<<q.hi<<' '<<w<<'\n';continue;}
      double mid=(q.lo+q.hi)*.5; todo.push_back({q.lo,mid,q.depth+1,w});todo.push_back({mid,q.hi,q.depth+1,w});
   }
 }
 f.close();if(!f||visits!=2*(open+excluded)-2)return 7;
 ofstream r(prefix+".json");if(!r)return 7;
 r<<setprecision(17)<<"{\"bounds\":[["<<seedbox.l<<","<<seedbox.u<<"],["<<seedbox_y.l<<","<<seedbox_y.u<<"]],\"source_cells\":"<<cells<<",\"angular_nodes\":"<<visits<<",\"angular_charts\":2,\"pending\":"<<open<<",\"excluded_leaves\":"<<excluded<<",\"max_depth\":"<<maxd<<",\"remaining_chart_length\":"<<unresolved<<",\"seconds\":"<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<",\"empty\":"<<(open?"false":"true")<<"}\n";
 r.close();return r?0:7;
}
