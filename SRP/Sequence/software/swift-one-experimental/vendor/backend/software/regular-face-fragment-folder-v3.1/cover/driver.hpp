template<class S> Words eval(SignedCell cell){
 const double w=ldexp(2.,-cell.lev);
 I box[2]={{-1+w*cell.x,-1+w*(cell.x+1)},{-1+w*cell.y,-1+w*(cell.y+1)}};
 proof_chart=cell.chart;proof_level=cell.lev;proof_x=cell.x;proof_y=cell.y;boxfold={box[0],box[1]};
 delta0=box[0]-C((box[0].l+box[0].u)*.5);delta1=box[1]-C((box[1].l+box[1].u)*.5);delta2=C(0);
 if constexpr(is_same_v<S,Q>)prepare_monomials();
 Eval<S> p; p.input=cell.words;p.word=0;
 for(int i=0;i<2;++i){
   S t; if constexpr(is_same_v<S,J>)t=variable(box[i],i);else if constexpr(is_same_v<S,T>)t=varT(box[i],i);else if constexpr(is_same_v<S,Q>)t=varQ(box[i],i);else t=box[i];
   S z=sq(t),d=S(C(1))+z;p.co[i]=((cell.chart>>i)&1? z-S(C(1)):S(C(1))-z)/d;p.si[i]=S(C(2))*t/d;
 }
 p.run();
 // A quick pass erases only prefixes it has exhausted before the first
 // survivor. Every unexamined alternative remains available to the children.
 if(first_sign_only)first_survivor=p.output;
 return first_sign_only && p.output.any() ? p.input : p.output;
}

struct ArithmeticPasses {
 bool quadratic,jets_only;
 Words evaluate(SignedCell cell,int k)const{
  bad=false;
  if(k==0)return eval<I>(cell);
  if(k==2)return eval<J>(cell);
  return quadratic?eval<Q>(cell):jets_only?eval<J>(cell):eval<T>(cell);
 }
 Words all(SignedCell cell,int count,Words* witnesses=nullptr)const{
  for(int k=0;k<count && cell.words.any() && !expired;k++){
   cell.words=evaluate(cell,k);
   if(witnesses)witnesses[k]=first_survivor;
  }
  return cell.words;
 }
};
static uint64_t leaf_first=0,leaf_fallback=0;

// A nonempty leaf only needs one sign that survives every enabled test.
// Different signs surviving different passes do not establish this condition.
Words examine(SignedCell cell,const ArithmeticPasses& tests,int passes,bool try_open_leaf){
 first_sign_only=quick_split || try_open_leaf;
 Words witness[3];
 Words live=tests.all(cell,passes,try_open_leaf?witness:nullptr);
 first_sign_only=false;
 if(expired || !try_open_leaf || !live.any())return live;
 SignedCell trial=cell;
 trial.words=witness[passes-1];
 if(trial.words.pop()==1){
  bool common=true;
  for(int k=0;k+1<passes && common;k++){
   if(trial.words.lo!=witness[k].lo || trial.words.hi!=witness[k].hi)
    common=tests.evaluate(trial,k).any();
   if(expired)return cell.words;
  }
  if(common){++leaf_first;return live;}
  // Only this particular word has just failed a prior arithmetic pass.
  live.lo&=~trial.words.lo; live.hi&=~trial.words.hi;
 }
 ++leaf_fallback;
 cell.words=live;
 return tests.all(cell,passes);
}

int main(int argc,char**argv){
 if(argc!=6 && argc!=7)return 2;
 ofstream local_ledger; if(const char* file=getenv("GEOMETRIC_ROOTS")){ifstream r(file);Root item;while(r>>item.id>>item.chart>>item.word>>item.xl>>item.xu>>item.yl>>item.yu)known_roots.push_back(item);if(!r.eof())return 2;local_ledger.open(string(argv[2])+".roots");proof_log=&local_ledger;}
 int depth=stoi(argv[3]),jets=stoi(argv[5]);double seconds=stod(argv[4]);
 vector<SignedCell> stack;if(string(argv[1])=="root"){
  Words all;for(int j=0;j<(1<<heightcount);++j)all.put(j);
  for(int k=0;k<4;++k)stack.push_back({k,0,0,0,all});
 }else{ifstream f(argv[1]);string l;while(getline(f,l)){SignedCell c;istringstream row(l);if(!(row>>c.chart>>c.lev>>c.x>>c.y>>c.words.lo>>c.words.hi))return 2; if(!(row>>c.tried))c.tried=-1; stack.push_back(c);}if(!f.eof())return 2;}
 uint64_t initial=stack.size(),visited=0,split=0,excluded=0,stored=0,quick_splits=0,reused_parents=0;double area=0,sw=0;
 ofstream out(argv[2]); ofstream fibers;if(argc==7){fibers.open(argv[6]);fibers<<setprecision(17);exported=&fibers;}
 auto save=[&](SignedCell c){out<<c.chart<<' '<<c.lev<<' '<<c.x<<' '<<c.y<<' '<<c.words.lo<<' '<<c.words.hi<<' '<<c.tried<<'\n';++stored;area+=ldexp(0.25,-2*c.lev);sw+=ldexp(0.25*c.words.pop(),-2*c.lev);};
 auto t=chrono::steady_clock::now();deadline=t+chrono::duration_cast<chrono::steady_clock::duration>(chrono::duration<double>(seconds));
 auto subdivide=[&](SignedCell c){
   ++split;
   for(int dx=0;dx<2;dx++)for(int dy=0;dy<2;dy++)
     stack.push_back({c.chart,c.lev+1,2*c.x+dx,2*c.y+dy,c.words});
 };
 const bool early_allowed=!exported && !proof_log && !getenv("GEOMETRIC_ALL_WORDS");
 const bool leaf_allowed=early_allowed && !getenv("GEOMETRIC_FULL_LEAVES");
 const ArithmeticPasses tests{getenv("GEOMETRIC_QUAD")!=nullptr,getenv("GEOMETRIC_JET")!=nullptr};
 while(!stack.empty()){
  if(chrono::steady_clock::now()>=deadline){expired=true;break;}
  SignedCell c=stack.back();stack.pop_back();
  if(c.tried>=depth&&!exported){save(c);continue;}
  // A committed terminal leaf was tested on these bounds. Its stored mask
  // contains every possible continuation. At a higher limit start with its children.
  if(c.tried==c.lev && c.lev<depth && !exported && !proof_log){
   ++reused_parents;subdivide(c);continue;
  }
  quick_split=early_allowed && c.lev<depth && c.words.pop()>1;
  // With Taylor enclosures enabled, a complete signed witness is cheap
  // enough to test at a parent and can remove the entire subtree.
  use_projected_parent=quick_split && c.lev<jets;
  bool try_open_leaf=leaf_allowed && c.lev>=depth && c.words.pop()>1;
  ++visited;
  Words w=examine(c,tests,c.lev<jets?1:tests.jets_only?2:3,try_open_leaf);
  if(expired){stack.push_back(c);break;}
  if(!w.any()){++excluded;continue;}c.words=w;
  if(c.lev>=depth){
   c.tried=c.lev;
   if(exported){export_fiber=true;export_id=stored;eval<T>(c);export_fiber=false;}
   save(c);continue;
  }
  if(quick_split)++quick_splits;
  subdivide(c);
 }
 for(auto c:stack)save(c);
 if(initial+3*split!=stored+excluded)return 3;
 cout<<setprecision(17)<<"{\"initial\":"<<initial<<",\"visited\":"<<visited<<",\"excluded\":"<<excluded<<",\"pending\":"<<stored<<",\"split\":"<<split<<",\"leaf_first\":"<<leaf_first<<",\"leaf_fallback\":"<<leaf_fallback<<",\"quick_splits\":"<<quick_splits<<",\"reused_parents\":"<<reused_parents<<",\"newton_cuts\":"<<newton_cuts<<",\"known_root_boxes\":"<<known_hits<<",\"branches\":"<<branches<<",\"pending_fraction\":"<<area<<",\"pending_word_area\":"<<sw<<",\"seconds\":"<<chrono::duration<double>(chrono::steady_clock::now()-t).count()<<",\"interrupted\":"<<(expired?"true":"false")<<",\"complete\":"<<(stored?"false":"true")<<"}";
}
