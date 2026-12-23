// Proper alternating four-links. See Forge 2.1, engine/hinge_metric.py.
// A,B,C,D are unit rays at O in cyclic order. Let A.B=C.D=s and
// B.C=D.A=t. With s+t nonzero, A,C are neither equal nor antipodal
// in an embedding. The two candidate rays D are the reflection of B
// across (A-C)^perp and its half-turn about A+C. The reflection either
// fixes B or makes one of the arcs AB,BC cross its opposite arc at the
// mirror plane. Hence only D=(s+t)(A+C)/(1+A.C)-B is admissible.
namespace alternating {
struct Link {
    int center,a,b,c;
    T sum;
    double lower;
};
vector<vector<Link>> lifts;

// Cosine of the interior angle. Restrict the optimization to faces
// with 3..6 vertices. The ordinary sphere operation handles the rest.
T corner(int n){
    if(n==3)return T(.5);
    if(n==4)return T(0);
    if(n==5)return T((I(1)-rootI(I(5)))*I(.25));
    return T(-.5);
}
}

void prepare_alternating(const vector<int>& at,const vector<vector<int>>& faces){
    using namespace alternating;
    lifts.assign(at.size(),{});
    vector<vector<array<int,3>>> links(at.size());
    for(const auto& f:faces){
        int n=int(f.size());
        for(int i=0;i<n;i++)
            links[f[i]].push_back({f[(i+n-1)%n],f[(i+1)%n],n});
    }
    for(int o=0;o<int(at.size());o++){
        const auto& link=links[o];
        if(link.size()!=4)continue;
        set<int> rays;
        for(auto [i,j,n]:link){rays.insert(i);rays.insert(j);}
        if(rays.size()!=4 || rays.count(o))continue;
        int d=*max_element(rays.begin(),rays.end(),[&](int i,int j){return at[i]<at[j];});
        if(at[o]>=at[d] || program[at[d]].type!=3)continue;
        auto size_of=[&](int i,int j){
            for(auto [a,b,n]:link)if((i==a && j==b)||(i==b && j==a))return n;
            return 0;
        };
        int a=-1,b=-1,c=-1;
        for(int v:rays)if(v!=d){
            if(!size_of(v,d))b=v;
            else if(a<0)a=v;
            else c=v;
        }
        if(a<0 || b<0 || c<0)continue;
        int n=size_of(a,b),m=size_of(b,c);
        if(n<3 || n>6 || m<3 || m>6 || n!=size_of(c,d) || m!=size_of(d,a))continue;
        T sum=corner(n)+corner(m);
        // Cauchy applied to B.(A+C) gives 1+A.C >= (s+t)^2/2.
        double lower=(sq(sum.box())*I(.5)).l;
        if(lower>0)lifts[d].push_back({o,a,b,c,sum,lower});
    }
}

bool alternating_point(const Op& op,P& point){
    for(const auto& link:alternating::lifts[op.v]){
        int o=link.center,a=link.a,b=link.b,c=link.c;
        if(!placed[o] || !placed[a] || !placed[b] || !placed[c])continue;
        P sum=(points[a]-points[o])+(points[c]-points[o]);
        T den=T(2)-norm(points[a]-points[c])*T(.5);
        den.l=max(den.l,link.lower);
        den.h=min(den.h,2.);
        if(!(den.l<=den.h))continue;
        point=points[o]+sum*(link.sum/den)-(points[b]-points[o]);
        return true;
    }
    return false;
}
