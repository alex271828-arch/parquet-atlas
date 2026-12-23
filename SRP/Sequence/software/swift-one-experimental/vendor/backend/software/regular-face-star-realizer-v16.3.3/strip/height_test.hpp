// Signed height is a second cover of the same dyadic source rectangle.
// A source box may be removed only after every height slice and both circle modes fail.
struct HeightTest {
 Chart<I> ordinary;
 Chart<J> centered;
 uint64_t tested=0, excluded=0, second_tested=0;
 void constants(){ordinary.constants();centered.constants();}

 bool possible(const Cell& cell,I u,I angle,const vector<Tet>& ws,int steps){
  ++tested;
  bad=false;
  auto bridge=ordinary.circle(angle,cell.it);
  auto rays=[&](pair<I,I> c){
   // e.x and the bridge axial coordinate both reverse at the second center.
   I x=ordinary.cs60*ordinary.cs108-ordinary.ss60*ordinary.ss108*c.first;
   I y=ordinary.ss60*ordinary.cs108+ordinary.cs60*ordinary.ss108*c.first;
   I z=-ordinary.ss108*c.second;
   I d=x*ordinary.cs60+ordinary.ss60*(y*bridge.first+z*bridge.second);
   return array<I,3>{y,z,C(1)+C(2)*d};
  };
  auto first=rays(ordinary.other(u,cell.iu)),second=rays(ordinary.circle(u,cell.iu));
  bool use_second=finite(second[2]) && (!finite(first[2]) || second[2].u<first[2].l);
  ordinary.second_lift=centered.second_lift=use_second;
  if(use_second)++second_tested;
  auto [y,z,r]=use_second?second:first;
  if(finite(r)&&r.u<0){++excluded;return false;}
  if(!finite(r))r={0,3};
  else{r.l=max(0.,r.l);r.u=min(3.,r.u);}
  if(r.l>r.u){++excluded;return false;}
  I height=rootI(r);
  if(!finite(height))height={0.,2.};
  if(use_second?bool(cell.word&2):!(cell.word&1))height=-height;
  ordinary.source_cos=centered.source_cos=bridge.first;
  ordinary.source_sin=centered.source_sin=bridge.second;
  I side=y*bridge.second-z*bridge.first;
  int pieces=cell.level<14?4:cell.level<20?8:16;
  int limit=min(steps,max(6,cell.level-2));
  if(cell.level==44)limit=steps;
  double left=height.l;
  for(int i=0;i<pieces;++i){
   double right=i+1==pieces?height.u:height.l+(height.u-height.l)*(i+1)/pieces;
   for(int mode:{-1,1}){
    if(finite(side) && ((mode>0 && side.u<0)||(mode<0 && side.l>0)))continue;
    ordinary.mode=centered.mode=mode;
    I slice{min(left,right),max(left,right)};
    bool live=true;
    for(int pass=0;pass<3;++pass){
     if(!ordinary.admissible(u,slice,cell.iu,cell.it,cell.word,ws,limit)){live=false;break;}
     bad=false;delta0=u-C((u.l+u.u)*.5);delta1=slice-C((slice.l+slice.u)*.5);delta2=C(0);
     if(!centered.admissible(variable(u,0),variable(slice,1),cell.iu,cell.it,cell.word,ws,limit)){
      live=false;break;
     }
     I next=centered.height_bound;
     if(next.u-next.l>=.75*(slice.u-slice.l))break;
     slice=next;
    }
    if(live)return true;
   }
   left=right;
  }
  ++excluded;return false;
 }
};
