"""Two algebraic witnesses for the Pass 16 bodies, shown in a common projection."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import Patch, Polygon
import numpy as np

from parquet_c20_collar import collar_frame, cut_antiprism, code, edges, unit
from parquet_f_cap_witnesses import add, cross, dot, scale, sub
from parquet_gj_angle_checks import c, s
from parquet_hp_outer import ball
from parquet_mixed_chains import REAL
from parquet_z_trivalent_totals import OUT, read


def witness(cut):
    # A regular unit-edge octagon in the seam plane, and the parallel unit square above it.
    zero, one = REAL(0), REAL(1)
    z = (zero,zero,one)
    q = (one/(2*((1+c(8))/2).sqrt()),zero,zero)
    pts = {}
    for i in range(8):
        pts[i] = q
        q = (-c(8)*q[0]-s(8)*q[1],s(8)*q[0]-c(8)*q[1],zero)
    rim = tuple(range(8))
    assert all(dot(sub(pts[a],pts[b]),sub(pts[a],pts[b]))==1 for a,b in edges(rim))
    square = []
    for j in range(0,8,2):
        foot = scale(unit(add(pts[j],pts[j+1])),one/REAL(2).sqrt())
        lateral = sub(foot,pts[j])
        square.append(add(foot,scale(z,(one-dot(lateral,lateral)).sqrt())))
    top = tuple(range(8,16 if cut else 12))
    for i in range(8 if cut else 4):
        pts[8+i] = scale(add(pts[i],square[i//2]),one/2) if cut else square[i]
    cap = [(top,(len(top),)*len(top))]
    for i,(a,b) in enumerate(edges(rim)):
        if cut:
            r = (a,b,top[(i+1)%8],top[i])
        elif i%2:
            r = (a,b,top[((i+1)//2)%4],top[i//2])
        else:
            r = (a,b,top[i//2])
        w = (4,)*4 if i%2 else ((3,3,6,6) if cut else (3,)*3)
        cap.append((r,w))
    fs = cut_antiprism(cap,rim)
    floor = fs[-1][0]
    q,h = collar_frame(8)
    for i,(a,b) in enumerate(edges(rim)):
        u = unit(sub(pts[b],pts[a]))
        offset = sub(scale(cross(u,z),q),scale(z,h))
        pts[floor[2*i]] = add(pts[a],scale(add(scale(u,one/2),offset),one/2))
        pts[floor[2*i+1]] = add(pts[b],scale(sub(offset,scale(u,one/2)),one/2))
    for ring,word in fs:
        a,b,d = [pts[v] for v in ring[:3]]
        n = cross(sub(b,a),sub(d,b))
        assert all(dot(n,sub(pts[v],a))==0 for v in ring)
        off = [REAL.cmp(dot(n,sub(p,a)),0) for i,p in pts.items() if i not in ring]
        assert set(off) in ({1},{-1})
        for i,v in enumerate(ring):
            u = unit(sub(pts[ring[i-1]],pts[v]))
            w = unit(sub(pts[ring[(i+1)%len(ring)]],pts[v]))
            assert dot(u,w)==c(word[i])
    return pts, fs, top, floor


def draw():
    models=read('parquet-c16-direct-caps.json')['models']
    eye=np.array((-.72,1.,.46))
    eye/=np.linalg.norm(eye)
    side=np.cross((0.,0.,1.),eye)
    side/=np.linalg.norm(side)
    up=np.cross(eye,side)
    light=eye-.5*side+.4*up
    light/=np.linalg.norm(light)
    palette={'top':'#83bfc1','cap':'#418b8e','T':'#ffd697','Z':'#e99a4d','base':'#9caac5'}
    fig,axes=plt.subplots(1,2,figsize=(7.6,3.0))
    fig.subplots_adjust(left=.015,right=.985,top=.85,bottom=.20,wspace=.02)
    for cut,ax in zip((False,True),axes):
        exact, fs, top, floor = witness(cut)
        assert models[code(fs)]['first_layer']==('ZZZZ' if cut else 'TTTT')
        pts={i:np.array([float(ball(x)) for x in p]) for i,p in exact.items()}
        center=np.mean(list(pts.values()),axis=0)
        for ring,_ in fs:
            vs=[pts[v] for v in ring]
            n=np.cross(vs[1]-vs[0],vs[2]-vs[0])
            n/=np.linalg.norm(n)
            if n@(vs[0]-center)<0:
                n=-n
            if n@eye<=0:
                continue
            if ring==top:
                level='top'
            elif ring==floor:
                level='base'
            elif set(ring).intersection(floor):
                level='T' if len(ring)==3 else 'Z'
            else:
                level='cap'
            rgb=np.array(to_rgb(palette[level]))*(.78+.22*max(0.,n@light))
            ax.add_patch(Polygon([(p@side,p@up) for p in vs],facecolor=rgb,edgecolor='#264453',lw=.85))
        ax.set(xlim=(-1.52,1.52),ylim=(-.99,1.00),aspect='equal')
        ax.axis('off')
        ax.set_title('Horizontally cut square cupola' if cut else 'Square cupola',fontsize=11,color='#224353')
    fig.legend([Patch(facecolor=palette[key],edgecolor='#405464',linewidth=.6) for key in ('T','Z','cap','top')],
               ('Collar triangle','Collar trapezoid','Cap sides','Top face'),ncol=4,loc='lower center',
               frameon=False,fontsize=8.5,columnspacing=1.5,handlelength=1.25)
    for ext in ('pdf','png'):
        fig.savefig(OUT/f'parquet-c16-examples.{ext}',bbox_inches='tight',pad_inches=.08,dpi=195)
    plt.close(fig)


if __name__=='__main__':
    draw()
