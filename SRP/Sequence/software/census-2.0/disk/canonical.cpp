#include "canonical.hpp"
// Canonicalize a stream of JSON face lists, ignoring vertex names, face order and reflection.
#include <algorithm>
#include <cctype>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using Cycle=vector<int>;
using Faces=vector<Cycle>;
Faces parse(const string &s){
    Faces fs;int depth=0;
    for(size_t i=0;i<s.size();){
        char c=s[i++];if(c=='['){if(++depth==2)fs.emplace_back();}
        else if(c==']')--depth;
        else if(isdigit(c)){
            if(depth!=2)throw runtime_error("expected face cycle");
            int value=c-'0';while(i<s.size() && isdigit(s[i]))value=value*10+s[i++]-'0';
            fs.back().push_back(value);
        }
    }
    if(depth || fs.empty())throw runtime_error("incomplete map");return fs;
}
int main(){
    ios::sync_with_stdio(false);
    string line;
    while(getline(cin,line)){
        canonical::write(cout, canonical::canon(parse(line)));
        cout << '\n';
    }
    return !cout || !cin.eof();
}
