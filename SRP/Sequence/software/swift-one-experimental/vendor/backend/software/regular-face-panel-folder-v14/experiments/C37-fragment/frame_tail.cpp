// Conservative boxed rigid motions between transported oriented frames.
struct Motion{I m[3][4];};
I union_i(I a,I b){return {min(a.l,b.l),max(a.u,b.u)};}
I intersect_i(I a,I b){return {max(a.l,b.l),min(a.u,b.u)};}
bool overlap_i(I a,I b){return a.l<=b.u&&b.l<=a.u;}
Motion wide(){Motion m;for(int i=0;i<3;i++)for(int j=0;j<4;j++)m.m[i][j]=j==3?I{-64,64}:I{-1,1};return m;}
Motion combine(Motion a,Motion b){
 Motion c;
 for(int i=0;i<3;i++)for(int j=0;j<4;j++){
  I sum=j==3?a.m[i][3]:C(0);
  for(int k=0;k<3;k++)sum=sum+a.m[i][k]*b.m[k][j];
  c.m[i][j]=j==3?sum:intersect_i(sum,{-1,1});
 }
 return c;
}
Motion inverse_motion(Motion a){
 Motion b;
 for(int i=0;i<3;i++){
  I d=C(0);
  for(int j=0;j<3;j++){b.m[i][j]=a.m[j][i];d=d+b.m[i][j]*a.m[j][3];}
  b.m[i][3]=C(0)-d;
 }
 return b;
}
bool overlap_m(const Motion&a,const Motion&b){
 for(int i=0;i<3;i++)for(int j=0;j<4;j++)
  if(!overlap_i(a.m[i][j],b.m[i][j]))return false;
 return true;
}
struct Projection{Motion f=wide();I bcos={-1,1};bool empty=false;};
template<class S> Projection observe(Chart<S>& ch,S u,S t,const Cell& cell){
 ch.outgoing_cos={-1,1};bad=false;Projection val;
 try{ch.geometry(u,t,cell.iu,cell.it,cell.word);}
 catch(Empty&){val.empty=true;return val;}
 catch(Unknown&){}
 val.bcos=ch.outgoing_cos;
 if(!ch.has(V0)||!ch.has(V1)||!ch.has(V2)||!ch.has(VS))return val;
 bad=false;
 auto origin=ch.P[V0],e=ch.sub(ch.P[V1],origin);
 auto l=ch.mul(C(1)/ch.ss60,ch.sub(ch.sub(ch.P[V2],origin),ch.mul(C(.5),e)));
 auto n=ch.crossp(e,l);I side=ch.dotp(n,ch.sub(ch.P[VS],origin));
 // In each normalized source chart, native 10 has z=-sin(108)*sin(other)<0.
 // Either handedness is legal if the signed side has not separated.
 for(int i=0;i<3;i++){
  I nn=I(n[i]);if(side.l>=0)nn=C(0)-nn;
  else if(!(side.u<=0))nn=union_i(nn,C(0)-nn);
  I observed[]={I(e[i]),I(l[i]),nn,I(origin[i])};
  for(int j=0;j<4;j++)if(finite(observed[j]))val.f.m[i][j]=intersect_i(val.f.m[i][j],observed[j]);
 }
 return val;
}
struct Group{I in,out;Motion f;vector<int> links;bool supported=false;};
int main(int argc,char**argv){
 if(argc!=7)return 2;
 ifstream src(argv[1]);ofstream dest(argv[2]),journal(argv[3]);if(!src||!dest||!journal)return 2;
 int grid=stoi(argv[4]);int order=stoi(argv[5]);unsigned long long cap=stoull(argv[6]);if(grid<0||grid>19||order!=5)return 2;
 map<array<int,5>,int> group_idx;vector<Group> groups;
 Chart<I> simple;Chart<J> jet;simple.constants();jet.constants();if(bad)return 2;
 vector<pair<Cell,int>> cells;
 Cell cell;
 while(src>>cell.iu>>cell.it>>cell.word>>cell.level>>cell.x>>cell.y){
  if(grid>cell.level)return 2;
  double step=ldexp(1.,-cell.level);I u{cell.x*step,(cell.x+1)*step},t{-1+2*cell.y*step,-1+2*(cell.y+1)*step};
  bad=false;I incoming=simple.circle(u,cell.iu).first;auto v=observe(simple,u,t,cell);
  bad=false;delta0=u-C((u.l+u.u)*.5);delta1=t-C((t.l+t.u)*.5);delta2=C(0);
  auto jv=observe(jet,variable(u,0),variable(t,1),cell);
  if(v.empty||jv.empty){cells.push_back({cell,-1});continue;}
  I outgoing=intersect_i(v.bcos,jv.bcos);if(outgoing.l>outgoing.u){cells.push_back({cell,-1});continue;}
  Motion fm;bool empty=false;
  for(int i=0;i<3;i++)for(int j=0;j<4;j++){
   fm.m[i][j]=intersect_i(v.f.m[i][j],jv.f.m[i][j]);if(fm.m[i][j].l>fm.m[i][j].u)empty=true;
  }
  if(empty){cells.push_back({cell,-1});continue;}
  array<int,5> key={cell.iu,cell.it,cell.word,int(cell.x>>(cell.level-grid)),int(cell.y>>(cell.level-grid))};
  auto [it,fresh]=group_idx.emplace(key,groups.size());int g=it->second;
  if(fresh)groups.push_back({incoming,outgoing,fm});
  else{
   auto& h=groups[g];h.in=union_i(h.in,incoming);h.out=union_i(h.out,outgoing);
   for(int i=0;i<3;i++)for(int j=0;j<4;j++)h.f.m[i][j]=union_i(h.f.m[i][j],fm.m[i][j]);
  }
  cells.push_back({cell,g});
 }
 if(!src.eof())return 2;
 const int n=groups.size();vector<Motion> back;
 if(const char* file=getenv("FRAME_DIAGNOSTICS")){
  ofstream log(file);log<<setprecision(17);
  for(int i=0;i<n;i++){
   const auto& h=groups[i];log<<i<<' '<<h.in.l<<' '<<h.in.u<<' '<<h.out.l<<' '<<h.out.u;
   for(auto& row:h.f.m)for(I z:row)log<<' '<<z.l<<' '<<z.u;
   log<<'\n';
  }
 }
 for(int i=0;i<n;i++){
  back.push_back(inverse_motion(groups[i].f));
  for(int j=0;j<n;j++)if(overlap_i(groups[i].out,groups[j].in))groups[i].links.push_back(j);
 }
 uint64_t cycles=0,pass=0;bool stopped=false;int anchor=0;
 // Rotations of the same five labels give the same feasibility test. Order by
 // the smallest group index to visit every possible cycle at least once.
 for(;anchor<n&&!stopped;anchor++){
  for(int b:groups[anchor].links){
   if(b<anchor)continue;
   Motion ab=combine(groups[anchor].f,groups[b].f);
   for(int c:groups[b].links){
    if(c<anchor)continue;
    for(int d:groups[c].links){
     if(d<anchor)continue;
     const Motion dc=combine(back[d],back[c]);
     for(int e:groups[d].links){
      if(e<anchor||!overlap_i(groups[e].out,groups[anchor].in))continue;
      if(++cycles>cap){stopped=true;break;}
      if(groups[anchor].supported&&groups[b].supported&&groups[c].supported&&groups[d].supported&&groups[e].supported)continue;
      Motion edc=combine(back[e],dc);
      if(overlap_m(ab,edc)){
       pass++;for(int g:{anchor,b,c,d,e})groups[g].supported=true;
      }
     }if(stopped)break;
    }if(stopped)break;
   }if(stopped)break;
  }
 }
 // If the loop stopped inside anchor a, no cycle with minimum >=a involves
 // an index <a, so those completed indices can still be excluded.
 if(stopped)for(int i=max(0,anchor-1);i<n;++i)groups[i].supported=true;
 uint64_t kept=0,rejected=0,local=0;
 for(auto& [x,g]:cells){
  if(g<0){local++;continue;}
  if(!groups[g].supported){rejected++;continue;}
  dest<<x.iu<<' '<<x.it<<' '<<x.word<<' '<<x.level<<' '<<x.x<<' '<<x.y<<'\n';kept++;
 }
 journal<<"{\"groups\":"<<n<<",\"cycles_examined\":"<<cycles<<",\"witness_cycles\":"<<pass<<",\"stopped\":"<<(stopped?"true":"false")
 <<",\"local\":"<<local<<",\"frame_excluded\":"<<rejected<<",\"retained\":"<<kept<<"}\n";
 return !dest||!journal;
}
