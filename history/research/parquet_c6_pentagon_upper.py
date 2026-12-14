"""Propagate both ends of the pentagon forced on a trapezoid station's upper base."""
from fractions import Fraction
from flint import ctx
from parquet_c6_pentagon_stations import (OutsideArchive,T,spokes,read,save,OUT,WILD,box,
                                         SIDE,menu,tips,verify_partition)
from parquet_trivalent_ring import trig_ball

SOURCE='parquet-c6-pentagon-stations-1048576.json.gz'


def joins(left,right):
    if left is WILD or right is WILD:return True
    return any(menu((a,5,b),(d,e))!=() for a,d in left for b,e in right)


def traces(st,i,n,*,omit_six_flank=False):
    z1,z2=(st.edges(Fraction(j,n)) for j in (i,i+1))
    z=[a.union(b) for a,b in zip(z1,z2)]
    h,p=spokes(6,st.r[0],z[-1],z[0])
    options=tips(menu((3,6),(h,)),True)
    if options is WILD:return None
    c3,s3=trig_ball(3);c6,s6=trig_ball(6);c5,s5=trig_ball(5)
    g=c3*c6+s3*s6*h
    kf=(g-c3*c5)/(s3*s5)
    # F meets the short-base pentagon K and the lower corner triangle at V.
    # If F is a triangle, W also lies on the face G across the edge from
    # the old pentagon flank L. If F is Z, then V and L are its two acute
    # ends, W is its obtuse end on K, and only K,F are prescribed at W.
    result=[]
    for a in options:
        lm=menu((5,3,a.outerleft),(p,a.fl))
        if lm==():continue
        if omit_six_flank and a.outerleft==6:
            assert (a.left,a.right,a.outerright)==(3,5,5)
            assert lm is not WILD and all(one and left==right==3 for left,fl,right,fr,one in lm)
            continue
        if a.left!=3 or a.outerleft!=3 or a.right!=a.outerright or a.right!=5 or lm is WILD:
            # An alternate face on the short base may remain alternate
            # throughout this box. Preserve that branch conservatively.
            return None
        for left,fl,right,fr,one in lm:
            lower=[(j,fl) for j in SIDE[left]]
            farfans=[((5,6),(kf,))]
            farfans.extend(((5,3,j),(kf,fr)) for j in SIDE[right])
            for w,hs in farfans:
                m=menu(w,hs)
                if m==():continue
                upper=WILD if m is WILD else [(far,fold) for j,fold,_,_,_ in m for far in SIDE[j]]
                result.append((lower,upper))
    return result


def test(st,i,n,*,omit_six_flank=False):
    t=traces(st,i,n,omit_six_flank=omit_six_flank)
    if t is None:return True
    if not t:return False
    # Six flanks alternating between the original and newly forced pentagons.
    # Across every P, its far apex must have one common spherical fan.
    lower={i:[j for j,r in enumerate(t) if joins(q[0],r[0])] for i,q in enumerate(t)}
    upper={i:[j for j,r in enumerate(t) if joins(q[1],r[1])] for i,q in enumerate(t)}
    for start in lower:
        v={start}
        for steps in (lower,upper)*3:
            v={j for i in v for j in steps[i]}
        if start in v:return True
    return False


def chunk(job):
    i,n,maximum=job
    with ctx.workprec(192):
        st=OutsideArchive(read('parquet-c6-quad-angular.json.gz')['rings'][127])
        for j,rows in enumerate(st.rows):
            st.rows[j]=[r for r in rows if r[0]==r[2]==T]
        todo=[(i,n)];excluded=[];kept=[]
        while todo:
            i,n=todo.pop()
            if not test(st,i,n) or (n>1048576 and 'ZZZ' not in box(st,i,n)):excluded.append((i,n))
            elif n==maximum:kept.append(i)
            else:todo.extend(((2*i,2*n),(2*i+1,2*n)))
        return excluded,kept


def run(maximum,workers):
    from multiprocessing import Pool
    data=read(SOURCE);n=data['maximum']
    cells=[i for i,row in data['kept'] if i>200000]
    assert all(row==['ZZZ'] for i,row in data['kept'] if i>200000)
    with Pool(workers) as p:r=p.map(chunk,[(i,n,maximum) for i in cells],chunksize=4)
    excluded=sorted(v for a,_ in r for v in a)
    kept=sorted(v for _,a in r for v in a)
    assert sum(Fraction(1,d) for _,d in excluded)+Fraction(len(kept),maximum)==Fraction(len(cells),n)
    out=dict(parent=SOURCE,parent_cells=cells,excluded=excluded,kept=kept,maximum=maximum)
    save(OUT/f'parquet-c6-pentagon-upper-{maximum}.json.gz',out)
    return out

if __name__=='__main__':
    import sys
    r=run(*map(int,sys.argv[1:]))
    print('remaining',len(r['kept']),r['kept'][:10],r['kept'][-10:])
