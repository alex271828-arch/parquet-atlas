using Points=std::array<V,24>;
static V box(P p){return {p[0].range,p[1].range,p[2].range};}
struct Crossing {std::vector<int> face; std::vector<std::pair<int,int>> edges;};
static std::vector<Crossing> crossings[4];
struct Chord {int a,b;I metric;};
static std::vector<Chord> chords[4];
static int strict(I q){return q.l>0?1:q.h<0?-1:0;}
static bool fits(const Points& points,int stage){
    for(const Chord& chord:chords[stage])
        if(empty(cut(norm(minus(points[chord.a],points[chord.b])),chord.metric)))return false;
    for(const auto& group:crossings[stage]){
        const auto& f=group.face;auto a=points[f[0]];
        auto n=cross(minus(points[f[1]],a),minus(points[f[2]],a));
        std::array<int,24> sides;sides.fill(2);
        auto side=[&](int v){if(sides[v]==2)sides[v]=strict(dot(n,minus(points[v],a)));return sides[v];};
        for(auto uv:group.edges){
            int u=uv.first,v=uv.second;if(side(u)*side(v)!=-1)continue;
            auto e=minus(points[v],points[u]);int common=0;
            for(size_t i=0;i<f.size();i++){
                auto p=minus(points[f[i]],points[u]),q=minus(points[f[(i+1)%f.size()]],points[u]);
                int s=strict(dot(e,cross(p,q)));
                if(!s || (common&&common!=s)){common=0;break;}common=s;
            }
            if(common)return false;
        }
    }
    return true;
}
