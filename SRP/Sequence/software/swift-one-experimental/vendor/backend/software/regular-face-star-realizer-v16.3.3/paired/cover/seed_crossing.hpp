// The oriented seed face is the convex regular pentagon in z=0.
// All endpoints passed here are vertices outside that face, along edges of
// the verified partial-face stencil. Only a strictly transverse intersection
// with the relative interior of the seed excludes a candidate.
template<class S> struct SeedFaceCrossing {
    V<I> corners[5];
    static V<I> bounds(const V<S>& p) { return {I(p.x),I(p.y),I(p.z)}; }
    SeedFaceCrossing(const V<S>& a,const V<S>& b,const V<S>& c,const V<S>& d,const V<S>& e)
        : corners{bounds(a),bounds(b),bounds(c),bounds(d),bounds(e)} {}

    bool crosses(V<I> a,V<I> b) const {
        if(bad || !finite(a.z) || !finite(b.z))return false;
        if(a.z.l>0 && b.z.u<0)swap(a,b);
        if(!(a.z.u<0 && b.z.l>0))return false;
        // Multiply the intersection point by the positive b.z-a.z. Its
        // planar determinant against each oriented side must be positive.
        for(int i=0;i<5;++i){
            const auto& p=corners[i];const auto& q=corners[(i+1)%5];
            auto x=q.x-p.x,y=q.y-p.y;
            I det=b.z*(x*(a.y-p.y)-y*(a.x-p.x))-a.z*(x*(b.y-p.y)-y*(b.x-p.x));
            if(bad){bad=false;return false;} // failure of this extra check retains the branch
            if(!finite(det)||det.l<=0)return false;
        }
        return true;
    }
    bool at(const V<S>& p,initializer_list<const V<S>*> neighbors) const {
        const auto a=bounds(p);
        for(auto q:neighbors)if(crosses(a,bounds(*q)))return true;
        return false;
    }
};
