bool conflict(const vector<Tet>& ws, int vertex=-1){
 if(use_transfer){
  for(const auto& row:mapped_folds){
   if (!has(row[0])||!has(row[1])||!has(row[2])||!has(row[3]))continue;
   if(vertex!=-1 && std::find(row,row+4,vertex)==row+4)continue;
   S cu=(cs60*cs108-C(1)+C(.5)*dist(P[row[0]],P[row[1]]))/(ss60*ss108);
   S ct=C(1)-C(2)*dist(P[row[2]],P[row[3]])/C(3);
   if(forbidden_transfer(I(cu),I(ct)))return true;
  }
 }
 for(const auto&t:ws)if(inside(t))return true;
 for(const auto&r:chord_rows){
  int a=r[0],b=r[1];if((vertex!=-1 && a!=vertex && b!=vertex)||!has(a)||!has(b))continue;
  I v=dist(P[a],P[b]),goal=r[2]==1?C(1):I(sq(phi));
  if(finite(v)&&(v.u<goal.l||v.l>goal.u))return true;
 }
 return bad_links();
}
bool extend_step(int index, const vector<Tet>& ws, int limit){
 if(index==limit)return true;
 const auto& op=next_vertices[index];int v=op[1],a=op[2],b=op[3],c=op[4];
 const auto original=known;
 for(int sign:{1,-1}){
  if(sign==-1 && op[0]==2)break;
  known=original;bad=false;
  try{
   if(op[0]==0)P[v]=twin(P[a],P[b],P[c],sign);
   else if(op[0]==1){S s,co;P[v]=apex(P[a],P[b],P[c],sign,s,co);}
   else P[v]=add(P[a],mul(phi,sub(P[c],P[b])));
   know(v);
   if(!conflict(ws,v)&&extend_step(index+1,ws,limit)){known=original;return true;}
  } catch(Empty&){continue;}catch(Unknown&){known=original;return true;}
 }
 known=original;return false;
}
bool admissible(S u,S t,int iu,int it,int word,const vector<Tet>& ws,int limit){
 bad=false;
 try{
  geometry(u,t,iu,it,word);
  if(conflict(ws))return false;
  const auto original=known;
  for(int w=0;w<16;w++){
   known=original;bad=false;
   try{
    P[18]=twin(P[10],P[5],P[25],(w&1)?1:-1);know(18);
    P[28]=twin(P[23],P[15],P[34],(w&2)?1:-1);know(28);
    P[19]=twin(P[25],P[18],P[31],(w&4)?1:-1);know(19);
    P[22]=twin(P[15],P[14],P[28],(w&8)?1:-1);know(22);
    if(!conflict(ws) && extend_step(0,ws,limit))return true;
   }catch(Empty&){continue;}catch(Unknown&){if(!conflict(ws))return true;}
  }
  return false;
 }catch(Empty&){return false;}catch(Unknown&){return !conflict(ws);}
}
};

struct Cell{int iu,it,word,level;uint64_t x,y;};
int main(int argc,char** argv){
 if(argc!=8 && argc!=9)return 2;
 if(argc==9 && !read_grid(argv[8]))return 2;
 int depth=stoi(argv[1]),limit=stoi(argv[2]);double seconds=stod(argv[3]);
 if(depth<1||depth>44||limit<0||limit>int(sizeof(next_vertices)/sizeof(*next_vertices))||!isfinite(seconds)||seconds<0)return 2;
 ifstream witnesses(argv[4]);if(!witnesses)return 2;vector<Tet> ws;Tet t;
 while(witnesses>>t.p>>t.a>>t.b>>t.c>>t.d){
  set<int> ids{t.p,t.a,t.b,t.c,t.d};if(ids.size()!=5||*ids.begin()<0||*ids.rbegin()>=64)return 2;ws.push_back(t);
 }
 if(!witnesses.eof())return 2;
 deque<Cell> todo;
 if(string(argv[5])=="root"){
  for(int iu=0;iu<2;iu++)for(int it=0;it<2;it++)for(int word=0;word<8;word++)todo.push_back({iu,it,word,0,0,0});
 }else{
  ifstream seed(argv[5]);Cell b;if(!seed)return 2;
  while(seed>>b.iu>>b.it>>b.word>>b.level>>b.x>>b.y){
   if(b.iu<0||b.iu>1||b.it<0||b.it>1||b.word<0||b.word>=8||b.level<0||b.level>depth||max(b.x,b.y)>=(1ULL<<b.level))return 2;
   todo.push_back(b);
  }if(!seed.eof())return 2;
 }
 ofstream out(argv[6]);if(!out)return 2;
 Chart<I> simple;Chart<J> jet;simple.constants();jet.constants();if(bad)return 2;
 uint64_t initial=todo.size(),visits=0,split=0,excluded=0,pending=0;
 int deepest=0,last=-1;auto start=chrono::steady_clock::now();
 auto keep=[&](Cell b){out<<b.iu<<' '<<b.it<<' '<<b.word<<' '<<b.level<<' '<<b.x<<' '<<b.y<<'\n';++pending;};
 while(!todo.empty()){
  if(seconds&&visits%128==0&&chrono::duration<double>(chrono::steady_clock::now()-start).count()>=seconds)break;
  Cell b=todo.front();todo.pop_front();++visits;double step=ldexp(1.,-b.level);
  if(last!=b.level){last=b.level;deepest=max(deepest,last);}
  I u{b.x*step,(b.x+1)*step},h{-1+2*b.y*step,-1+2*(b.y+1)*step};
  bool poss=simple.admissible(u,h,b.iu,b.it,b.word,ws,limit);
  if(poss && b.level>=6){
   bad=false;delta0=u-C((u.l+u.u)*.5);delta1=h-C((h.l+h.u)*.5);delta2=C(0);
   poss=jet.admissible(variable(u,0),variable(h,1),b.iu,b.it,b.word,ws,limit);
  }
  if(!poss){++excluded;continue;}
  if(b.level>=depth){keep(b);continue;}
  ++split;for(int i:{0,1})for(int j:{0,1})todo.push_back({b.iu,b.it,b.word,b.level+1,2*b.x+i,2*b.y+j});
 }
 while(!todo.empty()){keep(todo.front());todo.pop_front();}out.close();
 if(!out||initial+3*split!=excluded+pending)return 3;
 ofstream r(argv[7]);r<<"{\"initial\":"<<initial<<",\"visited\":"<<visits<<",\"split\":"<<split<<",\"excluded\":"<<excluded<<",\"pending\":"<<pending
 <<",\"deepest\":"<<deepest<<",\"seconds\":"<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<"}\n";
 r.close();return r?0:3;
}
