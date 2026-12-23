#pragma STDC FENV_ACCESS ON
#include <algorithm>
#include <array>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace std;
static thread_local bool bad=false;
static const double INF=numeric_limits<double>::infinity();
static_assert(numeric_limits<double>::is_iec559 && sizeof(double)==sizeof(uint64_t) && numeric_limits<double>::digits==53 && numeric_limits<double>::max_exponent==1024, "Interval kernel requires IEEE-754 binary64 doubles");
struct I { double l,u; };
I whole(){bad=true;return {-INF,INF};}
bool finite(I a){return isfinite(a.l)&&isfinite(a.u)&&a.l<=a.u;}
I checked(double l,double u){if(!isfinite(l)||!isfinite(u)||l>u)return whole();return {l,u};}
// For finite IEEE-754 binary64 values, adjacent numbers differ by one in
// sign-magnitude encoding. Keep libm handling for infinities and NaNs.
inline double down(double x){
 uint64_t bits;memcpy(&bits,&x,sizeof bits);uint64_t magnitude=bits&0x7fffffffffffffffull;
 if(magnitude==0)return -numeric_limits<double>::denorm_min();
 if(magnitude>=0x7ff0000000000000ull)return nextafter(x,-INF);
 bits+=(bits>>63)?uint64_t(1):uint64_t(-1);memcpy(&x,&bits,sizeof x);return x;
}
inline double up(double x){
 uint64_t bits;memcpy(&bits,&x,sizeof bits);uint64_t magnitude=bits&0x7fffffffffffffffull;
 if(magnitude==0)return numeric_limits<double>::denorm_min();
 if(magnitude>=0x7ff0000000000000ull)return nextafter(x,INF);
 bits+=(bits>>63)?uint64_t(-1):uint64_t(1);memcpy(&x,&bits,sizeof x);return x;
}
I C(double x){return {x,x};}
I operator+(I a,I b){if(!finite(a)||!finite(b))return whole();if(a.l==0&&a.u==0)return b;if(b.l==0&&b.u==0)return a;return checked(down(a.l+b.l),up(a.u+b.u));}
I operator-(I a){if(!finite(a))return whole();return {-a.u,-a.l};}
I operator-(I a,I b){return a+(-b);}
I operator*(I a,I b){if(!finite(a)||!finite(b))return whole();if((a.l==0&&a.u==0)||(b.l==0&&b.u==0))return C(0);double p[4]={a.l*b.l,a.l*b.u,a.u*b.l,a.u*b.u};for(double x:p)if(!isfinite(x))return whole();return checked(down(*min_element(p,p+4)),up(*max_element(p,p+4)));}
I operator/(I a,I b){if(!finite(a)||!finite(b)||b.l<=0&&b.u>=0)return whole();return a*checked(down(1/b.u),up(1/b.l));}
I sq(I a){if(!finite(a))return whole();double x=a.l*a.l,y=a.u*a.u;if(!isfinite(x)||!isfinite(y))return whole();return checked(a.l<=0&&a.u>=0?0:down(min(x,y)),up(max(x,y)));}
I rootI(I a){
 if(!finite(a)||a.u<0)return whole();if(a.u==0)return C(0);double lo=max(0.0,a.l),hi=a.u;
 double l=lo==0?0:max(0.0,down(sqrt(lo))),u=up(sqrt(hi));
 // Validate sqrt bounds using outward-rounded multiplication, so no
 // assumption about the library sqrt's final rounding is required.
 bool lok=lo==0,uok=false;
 for(int n=0;n<16&&!lok;n++){I z=sq(C(l));if(bad)return whole();if(z.u<=lo)lok=true;else l=max(0.0,down(l));}
 for(int n=0;n<16&&!uok;n++){I z=sq(C(u));if(bad)return whole();if(z.l>=hi)uok=true;else u=up(u);}
 if(!lok||!uok)return whole();return checked(l,u);
}


