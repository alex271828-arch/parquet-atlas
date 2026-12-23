// Local self-intersections. On a small sphere about a vertex each face
// contributes the minor arc between its two incident rays.
struct Link {
    int center;
    vector<int> rays;
    vector<array<int,3>> folds;
};
vector<vector<Link>> completed;
uint64_t chain_rejections, fold_rejections, arc_rejections, pierce_rejections;
void prepare_links(const vector<vector<pair<int,int>>>& links, const vector<int>& at,
                   const set<pair<int,int>>& edges){
    completed.assign(points.size(),{});
    for(int v=0;v<int(points.size());++v){
        if(links[v].size()<4 || links[v].size()>5)continue;
        Link link;link.center=v;
        int a=links[v][0].first,last=at[v];
        for(size_t j=0;j<links[v].size();++j){
            link.rays.push_back(a);
            last=max(last,at[a]);
            for(auto [b,c]:links[v])if(b==a){a=c;break;}
        }
        const auto& r=link.rays;
        for(int i:r)for(int j:r)if(i<j && !edges.count(minmax(i,j))){
            for(auto [k,t]:links[i])if(k!=v && edges.count(minmax(j,k)) && at[k]<=last){
                link.folds.push_back({i,j,k});
            }
        }
        if(r.size()==5 || !link.folds.empty())completed[last].push_back(link);
    }
}

// A two-sector chain c,d,e can cross a,b even when the side of d is
// undecided. For each possible side of d one of c,d and d,e crosses.
// At zero the common ray d hits the interior of a,b.
template<class Orientation>
bool intersects(const vector<int>& r, Orientation sign, bool chains_only){
    int n=r.size();
    for(int i=0;i<n;i++){
        int a=r[i],b=r[(i+1)%n],c=r[(i+2)%n],d=r[(i+3)%n];
        int s=sign(a,b,c);
        if(!s)continue;
        int e=r[(i+4)%n];
        if(chains_only && (n!=5 || sign(a,b,e)!=-s))continue;
        if(sign(b,c,d)!=s || sign(a,c,d)!=-s)continue;
        if(!chains_only && sign(a,b,d)==-s)return true;
        if(n==5 && sign(a,b,e)==-s && sign(b,d,e)==s && sign(a,d,e)==-s)return true;
    }
    return false;
}

// p,q are distinct rays ending at unit distance from both v and w.
// q-p is normal to w-v and to p+q-2v. Near a collision its magnitude
// disappears, but this normal can be well resolved. Keep both possible
// orientations of the normal unless each forces a local intersection.
bool folded_crossing(int i){
    for(const auto& link:completed[i]){
        int v=link.center;
        if(!placed[v] || any_of(link.rays.begin(),link.rays.end(),[](int a){return !placed[a];}))continue;
        auto sign=[&](int a,int b,int c){return exact_orient(v,a,b,c);};
        if(link.rays.size()==5 && intersects(link.rays,sign,true)){
            ++chain_rejections;
            return true;
        }
        for(auto fold:link.folds){
            int p=fold[0],q=fold[1],w=fold[2];
            if(!placed[w])continue;
            bool near=true;
            for(int j=0;j<3;j++)
                if(max(points[p][j].h-points[q][j].l,points[q][j].h-points[p][j].l)>.15)near=false;
            if(!near)continue;
            P u=points[p]-points[v],h=points[q]-points[v];
            P normal=cross(points[w]-points[v],u+h);
            auto test=[&](int orientation){
                auto oriented=[&](int a,int b,int c){
                    if((a!=p && b!=p && c!=p) || (a!=q && b!=q && c!=q))return sign(a,b,c);
                    // Cyclically move p to the first slot.
                    if(b==p){b=c;c=a;}else if(c==p){c=b;b=a;}
                    int factor=(b==q ? orientation : -orientation);
                    int other=(b==q ? c : b);
                    return factor*strict_sign(dot(cross(u,normal),points[other]-points[v]));
                };
                return intersects(link.rays,oriented,false);
            };
            if(test(1) && test(-1)){
                ++fold_rejections;
                return true;
            }
        }
    }
    return false;
}
