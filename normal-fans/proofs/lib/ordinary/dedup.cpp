// Canonical dart traversal, including reflection. Reject malformed records.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <string>
using namespace std;
constexpr int L=610;
int m, k[L], n[L], o[L], prev_[L], rev_[L];
u16string best;
bool smaller(int first,const int *f,const int *t){
    int label[L],queue[L],count=1;
    fill_n(label,m,-1);
    queue[0]=first;
    label[first]=0;
    bool tie=!best.empty();
    char16_t row[3*L];
    for(int i=0;i<m;i++){
        assert(i<count);
        int d=queue[i],a=f[d],b=t[d];
        if(label[a]<0) {label[a]=count;queue[count++]=a;}
        if(label[b]<0) {label[b]=count;queue[count++]=b;}
        int j=3*i;
        row[j]=k[d];row[j+1]=label[a];row[j+2]=label[b];
        if(tie)for(int z=j;z<j+3;z++){
            if(row[z]>best[z])return false;
            if(row[z]<best[z]){tie=false;break;}
        }
    }
    if(!tie)best.assign(row,3*m);
    return !tie;
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    map<u16string,int> counts;
    int total=0;
    while(cin>>m){
        assert(m>0&&m<=L);
        int mn=10;
        fill_n(prev_,m,-1);
        for(int d=0;d<m;d++){
            cin>>k[d]>>n[d]>>o[d];
            assert(cin&&((k[d]>=3&&k[d]<=6)||k[d]==8||k[d]==10)&&0<=n[d]&&n[d]<m&&0<=o[d]&&o[d]<m&&prev_[n[d]]<0);
            prev_[n[d]]=d;
            mn=min(mn,k[d]);
        }
        for(int d=0;d<m;d++){
            assert(o[o[d]]==d&&o[d]!=d);
            rev_[d]=n[o[prev_[d]]];
        }
        best.clear();
        for(int d=0;d<m;d++)if(k[d]==mn){
            smaller(d,n,o);smaller(d,prev_,rev_);
        }
        ++counts[best]; ++total;
    }
    assert(cin.eof());
    for(auto &[key,c]:counts){
        cout<<c;
        for(char16_t ch:key)cout<<' '<<int(ch);
        cout<<'\n';
    }
    cerr<<total<<" rooted, "<<counts.size()<<" distinct\n";
}
