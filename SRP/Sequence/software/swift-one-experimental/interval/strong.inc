// Additional necessary metric tests for Tor's partial interval placements.
// Width thresholds only decide which tests to try. Every rejection below
// requires a strict interval inequality on an original geometric condition.
namespace strong {
struct Bisector {
    int p, q;
    vector<int> anchors;
};
vector<Bisector> bisectors;
vector<vector<int>> common;
vector<vector<array<int,3>>> caps;
bool unit_edge(int a,int b){
    for(auto [v,r]:incident[a])if(v==b && r==1)return true;
    return false;
}

bool usable(int v){
    if(!placed[v])return false;
    for(const auto& x:points[v])if(!(x.h-x.l<0.2))return false;
    return true;
}

// Identical chord codes specify identical squared distances.
vector<int> equidistant(int p,int q){
    vector<int> result;
    for(auto [v,c]:incident[p])for(auto [w,d]:incident[q])
        if(v==w && c==d)result.push_back(v);
    return result;
}
}

void prepare_strong(const vector<int>& at, const vector<vector<int>>& faces){
    using namespace strong;
    const int n=int(at.size());
    // For any label U and square ABCD, d²(UA)+d²(UC)=d²(UB)+d²(UD).
    // Consequently three unit chords give the fourth. In particular U
    // may be the already placed, forbidden lift at a later sphere step.
    bool changed=true;
    while(changed){
        changed=false;
        for(const auto& f:faces)if(f.size()==4)for(int v=0;v<n;v++){
            if(find(f.begin(),f.end(),v)!=f.end())continue;
            int count=0,w=-1;
            for(int p:f){if(unit_edge(v,p))++count;else w=p;}
            if(count!=3)continue;
            incident[v].emplace_back(w,1);
            incident[w].emplace_back(v,1);
            if(at[v]>at[w])program[at[v]].checks.emplace_back(w,1);
            else program[at[w]].checks.emplace_back(v,1);
            changed=true;
        }
    }
    for(auto& o:program)if(o.type==3){
        if(!o.ab && unit_edge(o.A,o.B))o.ab=1;
        if(!o.ac && unit_edge(o.A,o.C))o.ac=1;
        if(!o.bc && unit_edge(o.B,o.C))o.bc=1;
        if(o.other<0 && o.d1==1 && o.d2==1 && o.d3==1)
            for(int w=0;w<n;w++)
                if(at[w]<at[o.v] && unit_edge(w,o.A) && unit_edge(w,o.B) && unit_edge(w,o.C)){
                    o.other=w;break;
                }
    }
    common.assign(n,{});
    caps.assign(n,{});
    bisectors.clear();
    for(const auto& o:program)if(o.type==3){
        for(const auto& f:faces)if(f.size()==4){
            for(int i=0;i<4;i++){
                int l=f[i],r=f[(i+1)%4],t=f[(i+2)%4],w=f[(i+3)%4];
                auto tip=[](int v,int p,int q){return unit_edge(v,p) && unit_edge(v,q);};
                if(tip(o.A,t,w) && ((tip(o.B,l,w) && tip(o.C,r,t)) ||
                                     (tip(o.C,l,w) && tip(o.B,r,t))))
                    caps[o.v].push_back({l,r,w});
            }
        }
        for(int w:equidistant(o.B,o.C))
            if(w!=o.A && at[w]<at[o.v])common[o.v].push_back(w);
    }
    for(int p=0;p<n;++p)for(int q=p+1;q<n;++q){
        auto anchors=equidistant(p,q);
        if(anchors.size()>=3)bisectors.push_back({p,q,anchors});
    }
}

// Called only for unit AB, AC and three unit distances to the new vertex.
// Put u=B-A, v=C-A, s=u+v, uv=u.v. The sphere foot is A+s/(2+2uv).
// Injectivity gives u!=v even if the interval for |u-v| contains zero.
// Both s and W-A are perpendicular to u-v. Projecting W-A orthogonally
// to s gives the altitude axis up to sign whenever that projection is
// nonzero. The caller takes both lifts and retains the original pivot
// if no such axis is certified.
bool strong_pivot(const Op& o,const P& s,const T& uv,P& delta){
    for(int w:strong::common[o.v])if(strong::usable(w)){
        P axis=cross(s,cross(s,points[w]-points[o.A]));
        T den=norm(axis);
        if(!(den.l>0))continue;
        T height2=(T(1)+T(2)*uv)/(T(2)*(T(1)+uv));
        delta=axis*root(height2/den);
        return true;
    }
    return false;
}

bool strong_reject(){
    using namespace strong;
    // The midpoint and all equidistant anchors lie in the perpendicular
    // bisector plane of the two distinct labels p and q.
    for(const auto& pair:bisectors){
        if(!usable(pair.p) || !usable(pair.q))continue;
        P sum=points[pair.p]+points[pair.q];
        int a=-1,b=-1;
        for(int w:pair.anchors)if(usable(w)){
            if(a<0)a=w;
            else if(b<0)b=w;
            else if(strict_sign(dot(cross(points[b]-points[a],points[w]-points[a]),
                                    sum-points[a]*T(2))))return true;
        }
    }
    // For a loose or missing X, its squared distances determine the dot
    // products U=(X-A).(B-A), V=(X-A).(C-A). Both Gram minors must be
    // nonnegative, even for collinear anchors. No division is needed.
    for(int v=0;v<int(points.size());++v)if(!usable(v)){
        const auto& row=incident[v];
        for(int i=0;i<int(row.size());++i){
            auto [a,ra]=row[i];
            if(!usable(a))continue;
            T r=R[ra];
            for(int j=0;j<i;++j){
                auto [b,rb]=row[j];
                if(!usable(b))continue;
                P u=points[b]-points[a];
                T uu=norm(u), U=(uu+r-R[rb])*T(0.5);
                if((r*uu-sq(U)).h<0)return true;
                for(int k=0;k<j;++k){
                    auto [c,rc]=row[k];
                    if(!usable(c))continue;
                    P z=points[c]-points[a];
                    T zz=norm(z), V=(zz+r-R[rc])*T(0.5);
                    T gram=r*norm(cross(u,z))-sq(U)*zz-sq(V)*uu+T(2)*U*V*dot(u,z);
                    if(gram.h<0)return true;
                }
            }
        }
    }
    return false;
}
