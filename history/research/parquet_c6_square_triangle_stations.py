"""Three complete triangle stations around the alternating rectangle/triangle hexagon.

All corner panels are triangles. The one-extra-sector tip folds have
independent exact searches. Here complete each tip with two new panels,
propagate both flank hinges across the rectangle ends, and test the far
end of the new spoke. Its two sectors and every side belonging to a
triangular new panel are shared by the same vertices and same faces.
"""
from fractions import Fraction
from itertools import product
from flint import ctx
from parquet_c6_quad_rims import Station, WORDS, LABELS, gap_possible, read, save, OUT
from parquet_z_4444_continuous_cover import fan_menu,CLOSED
from parquet_hp_outer import spokes,ball
from parquet_gj_angle_checks import fold_cosine
from parquet_octagon_33_rim import known_chain
from parquet_layer_links import dot,angle
from parquet_trivalent_ring import trig_ball
from parquet_c10_dimer_cycle import verify_partition

T=(3,3,3)
R=(4,)*4
class Ambiguous(Exception):
    pass

def finite(w,hs):
    x=fan_menu(w,hs,LABELS,gap_possible)
    if x is CLOSED or x is None:raise Ambiguous
    return x

def possible(w,hs):
    # Empty extra sector list may also denote a closed four/five-face link.
    # fan_menu detects that case before running the strict gap check.
    return sum(map(angle,w))<2 and fan_menu(w,hs,LABELS,gap_possible)!=()

def box(st,i,n,debug=False,omit_singles=None):
    lo,hi=[st.edges(Fraction(k,n)) for k in (i,i+1)]
    xs=[a.union(b) for a,b in zip(lo,hi)]
    l,r=spokes(6,st.r[0],xs[-1],xs[0])
    # l belongs to the triangle apex-side spokes, r to the rectangle flanks.
    if not st.choices(i,n):return False
    for propagate in (False,True):
        try:
            if not stations(l,r,debug,propagate,omit_singles):return False
        except Ambiguous:
            pass
    return True

def stations(l,r,debug,propagate=True,omit_singles=None):
    g=dot(*known_chain((3,3,3),(l,l))[::3])
    result=[]
    for a,ha,b,hb,single in finite((3,3,3),(l,l)):
        if single:continue
        ca,sa=trig_ball(a); cb,sb=trig_ball(b)
        middle=(g-ca*cb)/(sa*sb)
        def options(label,h):
            result=[]
            # P is read as B, apex, new spoke end W, ... . Reverse the
            # right panel in the same way, which preserves all dot products.
            for p in WORDS:
                if p[1]!=label:continue
                chain=known_chain((4,3,p[0]),(r,h))
                bg=dot(chain[0],chain[-1])
                for m,hm,k,hk,one in finite((4,3,p[0]),(r,h)):
                    if one and omit_singles is not None:
                        # Only the two equality tests proved separately may
                        # be released from an interval with its exact pin removed.
                        record=(label,b if label==a else a,p[0],m)
                        assert record in {(3,3,3,6),(4,3,4,5)},record
                        omit_singles.add(record)
                        continue
                    # New sector adjacent to the rectangle has label m, that
                    # adjacent to P has k. They coincide when one=True.
                    for f in WORDS:
                        if f[1]!=k:continue
                        # f is read as (the next vertex along P), B, ... .
                        # If P is a triangle that next vertex is W.
                        # If just one sector, f occupies the outer R edge
                        # after B, so its compatible endpoint label is f[2].
                        if one:
                            panels={f}
                            farangle=p[-1]
                            seam=hk
                        else:
                            cm,sm=trig_ball(m);ck,sk=trig_ball(k)
                            seam=(bg-cm*ck)/(sm*sk)
                            panels={q for q in WORDS if q[1]==m}
                            farangle=f[2]
                        result.append((p[2],len(p)==3,f[0],hk,m,hm,panels,farangle,seam,len(p)==len(f)==3 and not one))
            return result
        left,right=options(a,ha),options(b,hb)
        for v,u in product(left,right):
            w=[v[0],u[0]];hs=[middle]
            if v[1]:w.insert(0,v[2]);hs.insert(0,v[3])
            if u[1]:w.append(u[2]);hs.append(u[3])
            triangle = (v[2],v[0],u[0])
            angles = tuple(map(angle,triangle))
            same = (v[1] and u[1] and v[2]==u[2]
                    and max(angles)*2<sum(angles)<2
                    and dot(*known_chain(triangle,(v[3],middle))[::3]).contains(1))
            if not same and not possible(tuple(w),tuple(hs)):continue
            wm=fan_menu(tuple(w),tuple(hs),LABELS,gap_possible)
            if not propagate or same or wm is CLOSED or wm is None:
                result.append((v[4:9]+(None,),u[4:9]+(None,)))
                continue
            for wa,ls,wb,rs,_ in wm:
                result.append((v[4:9]+((wa,ls) if v[9] else None,),
                               u[4:9]+((wb,rs) if u[9] else None,)))
    def join(e,f):
        a,x,p,fl,h,gl=e;b,y,q,fr,k,gr=f
        if not x.overlaps(y):return False
        for w in p:
            # Read each top face as (far left, B_left, B_right, far right,...).
            # Its read from B_right in the other direction reverses the order.
            rev=tuple(w[(3-j)%len(w)] for j in range(len(w)))
            if rev not in q:continue
            adj={(z[0],z[1]) for z in WORDS}
            def extras(s):
                if s is None:return [((),())]
                a,t=s
                return [((v,),(t,)) for k,v in adj if k==a]
            for (la,lh),(ra,rh) in product(extras(gl),extras(gr)):
                if len(w)==3:
                    base=(fl,w[0],fr); base_h=(h,k)
                    # An incoming outer facet can already be the opposite
                    # flank of this triangular tip. Recognize the complete
                    # trivalent link before adjoining either extra sector.
                    aa=tuple(map(angle,base))
                    if (la or ra) and 2*max(aa)<sum(aa)<2:
                        if h.overlaps(ball(fold_cosine(fl,w[0],fr))) and k.overlaps(ball(fold_cosine(fr,w[0],fl))):
                            return True
                    if la and ra and la==ra:
                        # The two arriving facets could coincide at the apex.
                        ch=known_chain(la+base,lh+base_h)
                        if sum(map(angle,la+base))<2 and dot(ch[0],ch[-1]).contains(1):return True
                    if possible(la+base+ra,lh+base_h+rh):return True
                elif len(w)==4:
                    # Complete the two remote ends of the upper quadrilateral
                    # after imposing any sectors propagated along triangle sides.
                    wl=la+(fl,w[0]);wr=ra+(fr,w[3])
                    if sum(map(angle,wl))>=2 or sum(map(angle,wr))>=2:continue
                    lopts=finite(wl,lh+(h,));ropts=finite(wr,rh+(k,))
                    if any((v[2],u[2]) in adj and v[3].overlaps(u[3]) for v,u in product(lopts,ropts)):
                        return True
                else:return True
        return False
    if debug: print('station choices',len(result),flush=True)
    # A reflected end is already represented in result; seek three
    # stations around the seed with a consistent upper rectangle edge.
    if any(join(l,r) for l,r in result):return True
    adj=[{j for j,(ll,_) in enumerate(result) if join(r,ll)} for _,r in result]
    return any(i in adj[k] for i,js in enumerate(adj) for j in js for k in adj[j])

def job(args):
    i,n,limit=args
    with ctx.workprec(160):
        st=Station(read('parquet-c6-quad-angular.json.gz')['rings'][101])
        for j,rows in enumerate(st.rows):
            st.rows[j]=[z for z in rows if z[0]==z[2]==T and z[1]==((T if j%2 else R))]
        todo=[(i,n)];out=[];keep=[]
        while todo:
            j,m=todo.pop()
            if not box(st,j,m):out.append((j,m))
            elif m==limit:keep.append(j)
            else:todo.extend(((j*2,m*2),(j*2+1,m*2)))
    return out,keep

def run(limit,jobs,previous=4096):
    from multiprocessing import Pool
    if previous==64:
        data={'excluded':[]};seeds=range(previous)
    elif previous==4096:
        data=read('parquet-c6-quad-grown-4096-102.json.gz')[0]
        seeds=data['undecided']
    else:
        data=read(f'parquet-c6-square-TTT-stations-{previous}.json.gz')
        seeds=data['kept']
    ex=list(map(tuple,data['excluded']));keep=[]
    with Pool(jobs) as pool:
        for a,b in pool.imap_unordered(job,((i,previous,limit) for i in seeds),chunksize=5):
            ex.extend(a);keep.extend(b)
    verify_partition(ex+[(i,limit) for i in keep])
    save(OUT/f'parquet-c6-square-TTT-stations-{limit}.json.gz',dict(maximum=limit,kept=sorted(keep),excluded=sorted(ex)))
    print(len(keep),sorted(keep)[:32],flush=True)
if __name__=='__main__':
    import sys
    run(*map(int,sys.argv[1:]))
