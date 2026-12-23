// If b = L ± N completes [a,b,c,d,e], the unit bars b-u, c-u, a-v and
// e-v force both a fourth-sphere equation and a rank-two Gram equation.
// This returns possible signs for b, including both at a zero-height lift.
template<class S> unsigned pentagon_signs(const Sphere<S>& lift, Vec<S> a,
        Vec<S> u, Vec<S> v, Vec<S> center, S center_u2, S a_u2, S u_v2){
    const S one=S(C(1)), two=S(C(2)), half=S(C(.5));
    const S k=S(pentagon_cos72), s2=one-sq(k);
    // E=b-a, U=u-b, V=v-a; all three are unit vectors on an extension.
    const S x=half*(a_u2-two), P=half-k*x;
    const S left=s2*(one-sq(x))-sq(P);
    if(finite(left) && left.u<0)return 0;
    const S t=half*(a_u2+one-u_v2); // (u-a)·V
    const auto V=v-a, T=u-center;
    const S A=center_u2-two*dot(lift.base-center,T), B=-two*dot(lift.offset,T);
    const S y0=dot(lift.base-a,V), y1=dot(lift.offset,V);
    unsigned allowed=0;
    for(int i=0;i<2;++i){
        if(misses(i?A-B:A+B,C(0)))continue;
        const S y=i?y0-y1:y0+y1, Q=half+k*y, D=t-(one+x)*y;
        const S right=s2*(one-sq(y))-sq(Q);
        if(finite(right) && right.u<0)continue;
        // Determinant of the projected Gram matrix, without a division.
        if(!misses(left*right-sq(s2*D-P*Q),C(0)))allowed|=1u<<i;
    }
    return allowed;
}
