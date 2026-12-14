#include <algorithm>
#include <iostream>
#include <string>
#include <cassert>
using namespace std;
struct Face{int n=0, v[4], mask=0;};
int n, nf, degree[12], next_v[12][12], owner[12][12], obtuse[12], leftq[12];
Face face[20];
long long raw, degree_ok, marked, passed;
bool links(){
    int fold[12][12]{};
    for(int x=0;x<n;x++)if(degree[x]==3){
        for(int y=0;y<n;y++)if(owner[x][y]!=-1){
            int z=next_v[y][x], f=owner[x][z];
            int h=0;while(face[f].v[h]!=x)h++;
            int co=(face[f].mask>>h & 1) ? -1:1;
            // y-x-z are on the same face. The third neighbor t has opposite sector h.
            int t=next_v[z][x];
            if(fold[t][x] && fold[t][x]!=co)return false;
            if(degree[t]==4&&obtuse[t])return false;
            fold[x][t]=co;
        }
    }
    return true;
}
void search(int k,bool z){
    if(k==nf){
        if(!z)return;
        marked++;
        if(!links())return;
        passed++;
        for(int i=0;i<nf;i++){
            for(int j=0;j<face[i].n;j++)cout<<char('a'+face[i].v[j]);
            cout<<':'<<face[i].mask<<(i+1==nf?'\n':' ');
        }
        return;
    }
    Face &f=face[k];
    for(int m:{3,5,6,9,10,12}){
        bool ok=true;
        for(int j=0;j<4;++j){
            int x=f.v[j];leftq[x]--;obtuse[x]+=(m>>j)&1;
            if(degree[x]+obtuse[x]>5 || (degree[x]==3&&obtuse[x]==1&&!leftq[x]))ok=false;
        }
        f.mask=m;
        if(ok)search(k+1,z||(m!=5&&m!=10));
        for(int j=0;j<4;++j){
            int x=f.v[j];leftq[x]++;obtuse[x]-=(m>>j)&1;
        }
    }
}
void process(const string &s){
    raw++;
    for(int i=0,start=0;i<n;i++){
        int j=int(s.find(',',start));if(j<0)j=int(s.size());
        degree[i]=j-start;if(degree[i]>5)return;
        for(int k=start;k<j;k++)next_v[s[k]-'a'][i]=s[k+1==j?start:k+1]-'a';
        start=j+1;
    }
    degree_ok++;nf=0;
    for(int i=0;i<n;i++){
        for(int j=0;j<n;j++)owner[i][j]=-1;
        leftq[i]=0;
    }
    int i=0;
    for(char c:s){
        if(c==','){i++;continue;}
        int a=i,b=c-'a';
        if(owner[a][b]>=0)continue;
        Face &f=face[nf];f=Face();
        do{
            assert(f.n<4);f.v[f.n++]=a;owner[a][b]=nf;
            int w=next_v[a][b];a=b;b=w;
        }while(a!=i);
        if(f.n==4)for(int x:f.v)leftq[x]++;
        nf++;
    }
    sort(face,face+nf,[](const Face &a,const Face &b){return a.n<b.n;});
    int k=0;
    for(int j=0;j<nf;j++){
        Face &f=face[j];
        k+=f.n==3;
        for(int h=0;h<f.n;h++)owner[f.v[h]][f.v[(h+1)%f.n]]=j;
    }
    if(k<nf)search(k,false);
}
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    string s;while(cin>>n>>s){assert(4<=n&&n<=12);process(s);}
    cerr<<raw<<" "<<degree_ok<<" "<<marked<<" "<<passed<<"\n";
}
