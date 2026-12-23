// Two one-fold fragments are known in independent frames. Align their common
// segment and cover both relative orientations. A failed frame keeps the box.
struct PinChord {int u,v; A length2;};
struct PinRow {A x,y,h;};

static bool transverse_frame(P axis, const A& length2, P& e, P& i, P& j) {
    if(length2.range.l<=0)return false;
    e=times(A(1)/sqrt_real(length2),axis);
    int k=0;
    for(int l=1;l<3;l++)if(magnitude(e[l].range)<magnitude(e[k].range))k=l;
    P direction={0,0,0};direction[k]=A(1);
    P cross=cp(e,direction);A norm=n2(cross);
    if(!clip(norm,(A(1)-square(e[k])).range)||norm.range.l<=0)return false;
    i=times(A(1)/sqrt_real(norm),cross);j=cp(e,i);return true;
}

template<size_t NA,size_t NB,size_t M,class Finish>
static bool join_pins(const Positions& a,const Positions& b,int p,int q,
                      const std::array<int,NA>& va,const std::array<int,NB>& vb,
                      const std::array<PinChord,M>& bars,Finish finish){
    P u=neg(a[q],a[p]),v=neg(b[q],b[p]);A k=n2(u);
    if(!clip(k,n2(v).range))return false;
    P e,i,j,f,m,n;
    if(!transverse_frame(u,k,e,i,j)||!transverse_frame(v,k,f,m,n))return true;
    Positions X{},Y{};
    for(int l:va){P w=neg(a[l],a[p]);X[l]={dp(w,i),dp(w,j),dp(w,e)};}
    for(int l:vb){P w=neg(b[l],b[p]);Y[l]={dp(w,m),dp(w,n),dp(w,f)};}
    for(int sign:{-1,1}){
        std::array<PinRow,M> rows;
        for(size_t l=0;l<M;l++){
            const auto& bar=bars[l];P x=X[bar.u],y=Y[bar.v];
            rows[l]={x[0]*y[0]+A(sign)*x[1]*y[1],x[1]*y[0]-A(sign)*x[0]*y[1],
                     A(.5)*(n2(x)+n2(y)-bar.length2)-x[2]*y[2]};
        }
        A c(any),s(any);bool usable=false,ok=true;
        for(size_t l=0;l<M&&ok;l++)for(size_t h=0;h<l&&ok;h++){
            auto x=rows[l],y=rows[h];A den=x.x*y.y-x.y*y.x;
            A co=x.h*y.y-x.y*y.h,si=x.x*y.h-x.h*y.x;
            // These minors must satisfy the circle identity even if den=0.
            if(nonzero((square(co)+square(si)-square(den)).range)){ok=false;break;}
            if(!nonzero(den.range))continue;
            A cl=co/den,sl=si/den;
            if(!clip(cl,c.range)||!clip(sl,s.range)){ok=false;break;}
            c=cl;s=sl;usable=true;
        }
        if(!ok)continue;
        A C[2]={c,c},S[2]={s,s};int branches=1;
        if(!usable){
            int best=-1;double width=0;
            for(size_t l=0;l<M;l++){
                A norm=square(rows[l].x)+square(rows[l].y);
                if(norm.range.l>width){best=int(l);width=norm.range.l;}
            }
            if(best<0)return true;
            auto x=rows[best];A r=square(x.x)+square(x.y),h=r-square(x.h);
            if(h.range.h<0)continue;
            A height=sqrt_real(h);
            for(int z=0;z<2;z++){
                A w=A(z?1:-1)*height;
                C[z]=(x.x*x.h-x.y*w)/r; S[z]=(x.y*x.h+x.x*w)/r;
            }
            branches=2;
        }
        for(int z=0;z<branches;z++){
            c=C[z];s=S[z];
            if(!clip(c,any)||!clip(s,any)||nonzero((square(c)+square(s)-A(1)).range))continue;
            bool valid=true;
            for(const auto& row:rows)if(nonzero((row.x*c+row.y*s-row.h).range)){valid=false;break;}
            if(!valid)continue;
            Positions out=a;
            for(int l:vb)if(l!=p&&l!=q){
                P y=Y[l];
                out[l]=sum(a[p],sum(times(y[2],e),
                              sum(times(c*y[0]-A(sign)*s*y[1],i),times(s*y[0]+A(sign)*c*y[1],j))));
            }
            if(finish(out))return true;
        }
    }
    return false;
}
