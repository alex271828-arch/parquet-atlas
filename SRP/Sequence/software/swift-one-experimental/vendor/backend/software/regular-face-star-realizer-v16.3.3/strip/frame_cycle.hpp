// Every true return has a lexicographically least rotation, even with repeated groups.
struct CycleChecks { uint64_t transitions=0, cycles=0, witnesses=0, limited=0; };

static bool least_rotation_prefix(const vector<int>& word,int length){
 for(int shift=1;shift<length;++shift){
  if(word[shift]!=word[0])continue;
  // A partial word may compare only known symbols. A full word wraps around.
  const int known=length==int(word.size())?length:length-shift;
  for(int j=0;j<known;++j){
   int a=word[j],b=word[(shift+j)%word.size()];
   if(a<b)break;
   if(a>b)return false;
  }
 }
 return true;
}

CycleChecks check_frame_cycle(vector<Group>& groups,const vector<Motion>& back,
                              int order,uint64_t cap,bool (*expired)()=nullptr){
 CycleChecks checks;
 const int n=groups.size(),split=order/2;
 vector<int> ids(n),indegree(n),rank(n),word(order);
 for(int i=0;i<n;++i){
  ids[i]=i;groups[i].supported=false;
  for(int next:groups[i].links)++indegree[next];
 }
 // Choose sparse groups first. Rank affects scheduling; all groups remain eligible.
 sort(ids.begin(),ids.end(),[&](int a,int b){
  auto x=indegree[a]*groups[a].links.size(),y=indegree[b]*groups[b].links.size();
  return x==y?a<b:x<y;
 });
 for(int i=0;i<n;++i)rank[ids[i]]=i;
 vector<vector<int>> links(n);
 for(int i=0;i<n;++i){
  for(int next:groups[ids[i]].links)links[i].push_back(rank[next]);
  sort(links[i].begin(),links[i].end());
 }
 auto take_link=[&](){
  if(checks.transitions==cap || (expired && checks.transitions%128==0 && expired()))return false;
  ++checks.transitions;
  return true;
 };
 auto supported=[&](int r){return groups[ids[r]].supported;};
 for(int anchor=0;anchor<n;++anchor){
  if(all_of(ids.begin()+anchor,ids.end(),[&](int id){return groups[id].supported;}))break;
  word[0]=anchor;
  vector<bool> built(n,false);
  vector<vector<int>> endings(n);
  // Return false only when the work or wall-time quota was reached.
  auto visit=[&](auto&& self,int length,const Motion& head,const Motion& reverse)->bool{
   int last=word[length-1];
   bool final=length+1==order;
   const auto& row=links[last];
   auto begin=lower_bound(row.begin(),row.end(),anchor),end=row.end();
   if(final){
    if(!built[last]){
     for(auto it=begin;it!=end;++it){
      if(!take_link())return false;
      if(overlap_i(groups[ids[*it]].out,groups[ids[anchor]].in))endings[last].push_back(*it);
     }
     built[last]=true;
    }
    begin=endings[last].cbegin();end=endings[last].cend();
   }
   for(auto it=begin;it!=end;++it){
    if(!take_link())return false;
    int next=*it,id=ids[next];word[length]=next;
    if(!least_rotation_prefix(word,length+1))continue;
    if(final){
     if(all_of(word.begin(),word.end(),supported))continue;
     ++checks.cycles;
     // For order three the first inverse was accumulated on the second letter.
     if(overlap_m(head,combine(back[id],reverse))){
      ++checks.witnesses;
      for(int r:word)groups[ids[r]].supported=true;
     }
    }else if(length<split){
     if(!self(self,length+1,combine(head,groups[id].f),reverse))return false;
    }else if(length==split){
     if(!self(self,length+1,head,back[id]))return false;
    }else if(!self(self,length+1,head,combine(back[id],reverse)))return false;
   }
   return true;
  };
  const auto& first=groups[ids[anchor]].f;
  if(!visit(visit,1,first,first)){
   // Unexamined canonical words have minimum rank at least the interrupted anchor.
   for(int r=anchor;r<n;++r)if(!supported(r)){
    groups[ids[r]].supported=true;++checks.limited;
   }
   break;
  }
 }
 return checks;
}
