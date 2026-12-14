// Independent blind census for one pentagon, five triangles and five Z faces.
// Input contains simple planar rotations (-pa) with eleven vertices and twenty edges.
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
struct Range { int lo=1,hi=0; };
struct Face { vector<int> vertices, positions; };
struct Graph {
    array<vector<int>,11> rot;
    vector<Face> faces;
    vector<int> quads;
    array<array<int,11>,11> at{}, a{};
    explicit Graph(string text) {
        string r;istringstream in(text);
        for(int v=0;getline(in,r,',');++v)
            for(char ch:r) {at[v][ch-'a']=rot[v].size();rot[v].push_back(ch-'a');}
        bool seen[11][11]={};
        for(int v=0;v<11;v++)for(int w:rot[v])if(!seen[v][w]){
            int u=v,t=w; Face f;
            do {
                seen[u][t]=true;
                f.vertices.push_back(t);
                f.positions.push_back(at[t][u]);
                int s=rot[t][(at[t][u]+1)%rot[t].size()];u=t;t=s;
            }while(u!=v || t!=w);
            if(f.vertices.size()==4)quads.push_back(faces.size());
            faces.push_back(f);
        }
    }
    void setface(int iface,int off){
        auto const& f=faces[iface];int n=f.vertices.size();
        for(int j=0;j<n;j++)a[f.vertices[j]][f.positions[j]]=n==4?((j+off)%4<2?0:3):(n==3?0:2);
    }
    bool full_type() const {
        int p=0,t=0;
        for(auto& f:faces){p+=f.vertices.size()==5;t+=f.vertices.size()==3;}
        return p==1 && t==5 && quads.size()==5 && faces.size()==11;
    }
    bool angular(const vector<Range>& table) const {
        for(int u=0;u<11;u++){
            int n=rot[u].size(),key=1;
            if(n>5)return false;
            for(int j=0;j<n;j++)key=4*key+a[u][j];
            if(table[key].hi<table[key].lo)return false;
        }
        return true;
    }
    bool match(const vector<Range>& table) const {
        auto link=[&](int u,int v){
            int key=1,at0=at[u][v],n=rot[u].size();
            for(int j=0;j<n;j++)key=4*key+a[u][(at0+j)%n];
            return table[key];
        };
        for(int u=0;u<11;u++)for(int v:rot[u])if(v>u){
            Range x=link(u,v),y=link(v,u);
            if(max(x.lo,y.lo)>min(x.hi,y.hi))return false;
        }
        return true;
    }
};

int main(int argc,char **argv){
    if(argc!=2)throw runtime_error("supply exact hinge table");
    vector<Range> table(2048);ifstream ranks(argv[1]);int k,x,y;
    while(ranks>>k>>x>>y)table.at(k)={x,y};
    if(!ranks.eof())throw runtime_error("invalid hinge table");
    long long graphs=0,hosts=0,marked=0,valid=0,matching=0;int n;string text;
    while(cin>>n>>text){
        if(n!=11)throw runtime_error("expected eleven vertices");
        ++graphs;Graph g(text);
        if(!g.full_type())continue;
        ++hosts;
        for(int j=0;j<int(g.faces.size());j++)g.setface(j,0);
        for(int bits=0;bits<1024;bits++){
            ++marked;
            for(int j=0;j<5;j++)g.setface(g.quads[j],(bits>>(2*j))&3);
            if(!g.angular(table))continue;
            ++valid;if(!g.match(table))continue;
            ++matching;cout<<text;
            for(int v=0;v<11;v++){
                cout<<" ";for(int j=0;j<int(g.rot[v].size());j++)cout<<g.a[v][j];
            }
            cout<<"\n";
        }
    }
    cerr<<graphs<<" "<<hosts<<" "<<marked<<" "<<valid<<" "<<matching<<"\n";
}
