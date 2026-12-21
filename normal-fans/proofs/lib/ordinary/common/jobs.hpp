// A prefix records the indices of successive new faces, or minus the
// matching position for a cut. Cut the DFS into disjoint, restartable jobs.
string trail, input;
long long quota=0,visits=0;
int parts=0;
bool visit(){
 if(trail.size()<input.size())return true;
 if(quota && visits>=quota){
   ++parts;
   cout<<"+"<<trail<<' ';
   return false;
 }
 ++visits;
 return true;
}
struct Choice{
 bool ok;
 Choice(int code){
  assert(code>0&&code<4096);
  int h=trail.size();
  trail+=char(48+(code>>6));trail+=char(48+(code&63));
  ok=h>=input.size() || (input[h]==trail[h]&&input[h+1]==trail[h+1]);
 }
 ~Choice(){trail.resize(trail.size()-2);}
};
