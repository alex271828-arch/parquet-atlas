// Negative certificate. Check all ordered pairs by a second, elementary
// traversal. No candidate-suppression heuristic, lengths or iteration bound.
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>
using namespace std;
struct Map {
    string name;
    int n,faces;
    vector<int> k,next,twin,at;
    vector<vector<int>> node;
    bool read(){
        if(!(cin>>name>>n))return false;
        k.resize(n);next.resize(n);twin.resize(n);at.assign(n,-1);
        for(int d=0;d<n;d++){
            cin>>k[d]>>next[d]>>twin[d];
            assert(k[d]>=3 && 720%k[d]==0);
        }
        for(int i=0;i<n;i++)if(at[i]<0){
            int d=i,s=0;vector<int> row;
            do{
                assert(at[d]<0 && twin[twin[d]]==d);
                at[d]=int(node.size());row.push_back(d);
                s+=720/k[d];d=next[d];
            }while(d!=i);
            assert(s==720);node.push_back(row);
        }
        faces=2+n/2-int(node.size());
        return true;
    }
};
struct Target {
    const Map& b;
    vector<array<int,721>> turn;
    Target(const Map& b, bool flip):b(b),turn(b.n) {
        for(auto& row:turn)row.fill(-1);
        for(int d=0;d<b.n;d++){
            int q=0,y=d;
            do{
                y=b.next[y];q+=720/b.k[y];
                if(flip)turn[y][q]=d;
                else turn[d][q]=y;
            }while(y!=d);
        }
    }
    bool embeds(const Map& a)const{
        if(b.faces<=a.faces || b.n<a.n || b.node.size()<a.node.size())return false;
        int n=a.node.size();
        vector<vector<int>> possible(n);
        for(int i=0;i<n;i++){
            for(int d=0;d<b.n;d++){
                int x=d;
                for(int t:a.node[i]){x=turn[x][720/a.k[t]];if(x<0)break;}
                if(x==d)possible[i].push_back(d);
            }
            if(possible[i].empty())return false;
        }
        vector<int> order,weight(n),seen(b.node.size()),image(a.n,-1);
        for(int depth=0;depth<n;depth++){
            int j=-1;
            for(int i=0;i<n;i++)if(weight[i]>=0 &&
                (j<0 || weight[i]>weight[j] || (weight[i]==weight[j] && possible[i].size()<possible[j].size()))) j=i;
            assert(j>=0);order.push_back(j);weight[j]=-1;
            for(int e:a.node[j]){
                int r=a.at[a.twin[e]];
                if(weight[r]>=0)weight[r]++;
            }
        }
        auto visit=[&](auto& self,int depth)->bool{
            if(depth==n)return true;
            int j=order[depth];
            vector<int> added;
            for(int d:possible[j]){
                if(seen[b.at[d]])continue;
                auto mark=[&](int y){seen[b.at[y]]=1;added.push_back(b.at[y]);};
                mark(d);
                int x=d;
                for(int e:a.node[j])image[e]=x=turn[x][720/a.k[e]];
                bool ok=true;
                for(int e:a.node[j]){
                    int aim=image[a.twin[e]];
                    if(aim<0)continue;
                    int y=b.twin[image[e]];
                    while(y!=aim){
                        if(seen[b.at[y]] || turn[y][360]<0){ok=false;break;}
                        mark(y);
                        y=b.twin[turn[y][360]];
                    }
                    if(!ok)break;
                }
                if(ok && self(self,depth+1))return true;
                for(int t:added)seen[t]=0;
                added.clear();
                for(int e:a.node[j])image[e]=-1;
            }
            return false;
        };
        return visit(visit,0);
    }
};
int main(){
    vector<Map> all;
    for(;;){Map a;if(!a.read())break;all.push_back(std::move(a));}
    assert(cin.eof() && !all.empty());
    int tests=0;
    for(auto &b:all)for(bool flip:{false,true}){
        Target t(b,flip);
        for(auto &a:all)if(a.faces<b.faces){
            ++tests;
            if(t.embeds(a)){cerr<<a.name<<" is below "<<b.name<<'\n';return 1;}
        }
    }
    cout<<"Antichain verified across "<<tests<<" oriented comparisons\n";
}
