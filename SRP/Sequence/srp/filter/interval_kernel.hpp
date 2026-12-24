#pragma STDC FENV_ACCESS ON
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#if defined(__aarch64__) && defined(__ARM_NEON) && !defined(SRP_NO_NEON)
#include <arm_neon.h>
#define SRP_TAYLOR_NEON 1
#else
#define SRP_TAYLOR_NEON 0
#endif

using namespace std;
static thread_local bool bad=false;
static constexpr double INF=numeric_limits<double>::infinity();
static_assert(numeric_limits<double>::is_iec559 && sizeof(double)==sizeof(uint64_t) &&
              numeric_limits<double>::digits==53 && numeric_limits<double>::max_exponent==1024,
              "Interval kernel requires IEEE-754 binary64 doubles");

// Operations return an ordered finite interval or the entire real line.
// Storing [-x, y] as (x, y) makes outward rounding an upward step in both
// lanes, negation a swap and intersection a componentwise minimum.
struct I {
    I()=default;
#if SRP_TAYLOR_NEON
    float64x2_t bounds;
    I(double lo,double hi):bounds{-lo,hi} {}
    explicit I(float64x2_t v):bounds(v) {}
    double l() const {return -bounds[0];}
    double u() const {return bounds[1];}
#else
    double lo,hi;
    I(double a,double b):lo(a),hi(b) {}
    double l() const {return lo;}
    double u() const {return hi;}
#endif
};

inline I C(double x) {return {x,x};}
inline I whole() {bad=true;return {-INF,INF};}
inline I checked(double lo,double hi) {
    return isfinite(lo) && isfinite(hi) && lo<=hi ? I(lo,hi) : whole();
}
inline double magnitude(I a) {
#if SRP_TAYLOR_NEON
    return vmaxvq_f64(vabsq_f64(a.bounds));
#else
    return max(abs(a.l()),abs(a.u()));
#endif
}
inline bool finite(I a) {return magnitude(a)<INF;}

// Step to the next binary64 number. The sign bit reverses the order of
// adjacent encodings for negative numbers. Either signed zero steps to
// the smallest positive subnormal.
inline double up(double x) {
    if (x==0) return numeric_limits<double>::denorm_min();
    if (!isfinite(x)) return nextafter(x,INF);
    uint64_t bits;
    memcpy(&bits,&x,sizeof bits);
    bits+=(bits>>63)?uint64_t(-1):uint64_t(1);
    memcpy(&x,&bits,sizeof x);
    return x;
}
inline double down(double x) {return -up(-x);}

#if SRP_TAYLOR_NEON

inline float64x2_t swap_bounds(float64x2_t v) {return vextq_f64(v,v,1);}

inline I rounded(float64x2_t v) {
    if (!(vmaxvq_f64(vabsq_f64(v))<INF)) return whole();
    // Clear the sign of -0 before choosing a step of +1 or -1.
    auto zero=vreinterpretq_s64_u64(vceqzq_f64(v));
    auto bits=vbicq_s64(vreinterpretq_s64_f64(v),zero);
    auto step=vorrq_s64(vshrq_n_s64(bits,63),vdupq_n_s64(1));
    I result(vreinterpretq_f64_s64(vaddq_s64(bits,step)));
    return finite(result) ? result : whole();
}

inline I operator-(I a) {return I(swap_bounds(a.bounds));}
inline I operator+(I a,I b) {
    if (magnitude(a)==0) return b;
    if (magnitude(b)==0) return a;
    return rounded(vaddq_f64(a.bounds,b.bounds));
}
inline I operator*(I a,I b) {
    double x=magnitude(a),y=magnitude(b);
    if (!(x<INF && y<INF)) return whole();
    if (x==0 || y==0) return C(0);
    // At each endpoint t of b take both -a.l*t and -a.u*t in lane
    // zero, and a.l*t and a.u*t in lane one.
    auto extremes=[&](double t) {
        return vmaxq_f64(vmulq_n_f64(a.bounds,t),vmulq_n_f64(swap_bounds(a.bounds),-t));
    };
    return rounded(vmaxq_f64(extremes(b.l()),extremes(b.u())));
}
inline I reciprocal(I b) {
    return rounded(vdivq_f64(float64x2_t{-1.,1.},float64x2_t{b.u(),b.l()}));
}
inline I sq(I a) {
    if (!finite(a)) return whole();
    auto squares=vmulq_f64(a.bounds,a.bounds);
    double high=vmaxvq_f64(squares);
    if (a.l()<=0 && a.u()>=0) return checked(0,up(high));
    return rounded(float64x2_t{-vminvq_f64(squares),high});
}
// Select the smaller extent in each lane. On a tie keep the original
// endpoint, even if the two encodings of zero have opposite signs.
inline bool intersect(I &a,I b) {
    auto changes=vcltq_f64(b.bounds,a.bounds);
    a.bounds=vbslq_f64(changes,b.bounds,a.bounds);
    return vmaxvq_u32(vreinterpretq_u32_u64(changes))!=0;
}

#else

inline I operator-(I a) {return {-a.u(),-a.l()};}
inline I operator+(I a,I b) {
    if (!finite(a) || !finite(b)) return whole();
    if (magnitude(a)==0) return b;
    if (magnitude(b)==0) return a;
    return checked(down(a.l()+b.l()),up(a.u()+b.u()));
}
inline I operator*(I a,I b) {
    if (!finite(a) || !finite(b)) return whole();
    if (magnitude(a)==0 || magnitude(b)==0) return C(0);
    double p[]={a.l()*b.l(),a.l()*b.u(),a.u()*b.l(),a.u()*b.u()};
    for (double x:p) if (!isfinite(x)) return whole();
    return checked(down(*min_element(p,p+4)),up(*max_element(p,p+4)));
}
inline I reciprocal(I b) {return checked(down(1/b.u()),up(1/b.l()));}
inline I sq(I a) {
    if (!finite(a)) return whole();
    double x=a.l()*a.l(),y=a.u()*a.u();
    if (!isfinite(x) || !isfinite(y)) return whole();
    return checked(a.l()<=0 && a.u()>=0 ? 0 : down(min(x,y)),up(max(x,y)));
}
inline bool intersect(I &a,I b) {
    I joint(max(a.l(),b.l()),min(a.u(),b.u()));
    bool changed=joint.l()>a.l() || joint.u()<a.u();
    a=joint;
    return changed;
}

#endif

inline I operator-(I a,I b) {return a+(-b);}
inline I operator/(I a,I b) {
    if (!finite(b) || (b.l()<=0 && b.u()>=0)) return whole();
    return a*reciprocal(b);
}

inline I rootI(I a) {
    if (!finite(a) || a.u()<0) return whole();
    if (a.u()==0) return C(0);
    double lo=max(0.0,a.l()), hi=a.u();
    double l=lo==0?0:max(0.0,down(sqrt(lo))), u=up(sqrt(hi));
    // Verify sqrt by outward multiplication, independently of libm rounding.
    bool lok=lo==0,uok=false;
    for (int n=0;n<16 && !lok;++n) {
        I z=sq(C(l));
        if (bad) return whole();
        if (z.u()<=lo) lok=true;
        else l=max(0.0,down(l));
    }
    for (int n=0;n<16 && !uok;++n) {
        I z=sq(C(u));
        if (bad) return whole();
        if (z.l()>=hi) uok=true;
        else u=up(u);
    }
    return lok && uok ? checked(l,u) : whole();
}
