"""Two exact Johnson-solid cuts illustrating the distinct 20-gon cap belts."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import Patch, Polygon
from flint import ctx

from parquet_hp_outer import ball
from parquet_f_cap_witnesses import dot, sub
from parquet_mixed_chains import REAL
from parquet_sixty_q27_icosagon import j25, section
from parquet_sixty_q27_three_triangle_regular_cores import references
from parquet_z_4444_continuous_figures import norm
from parquet_z_trivalent_totals import OUT

COLORS = {'base': '#869ab6', 'triangle': '#f7d59c', 'Z': '#e89b51', 'cap': '#74bbad'}


def j24(antiprism):
    """The J24 and J25 sources use the same indexed unit-edge antiprism."""
    p, _ = antiprism
    a = (10*(5-REAL(5).sqrt())).sqrt()/20
    b = (1+REAL(5).sqrt())/4
    radius = (10*(5+REAL(5).sqrt())).sqrt()/10
    apothem = (5*(5+2*REAL(5).sqrt())).sqrt()/10
    h = p[0][2] + 2*a
    upper = [(b,a),(-b,a),(REAL(1)/2,-apothem),(-REAL(1)/2,-apothem),(REAL(0),radius)]
    points = {i:p[i] for i in range(20)}
    points.update({20+i:(x,y,h) for i,(x,y) in enumerate(upper)})
    _, _, faces, _ = next(row for row in references() if row[0]=='J24')
    for face in faces:
        for i,j in zip(face,face[1:]+face[:1]):
            edge = sub(points[i],points[j])
            assert dot(edge,edge)==1
    return points, faces


def draw():
    rotunda = j25()
    shapes = [section(*s) for s in (j24(rotunda),rotunda)]
    eye = norm(np.array((.58,1.,-.22)))
    right = norm(np.cross((0.,0.,1.),eye))
    up = np.cross(eye,right)
    light = norm(eye+.7*up-.5*right)
    fig, axs = plt.subplots(1,2,figsize=(7.55,2.88))
    fig.subplots_adjust(left=.015,right=.985,bottom=.21,top=.85,wspace=.09)
    for ax, (points,rings),title in zip(axs,shapes,
            ('(3, 4)   ·   Pentagonal cupola','(3, 5)   ·   Pentagonal rotunda')):
        p = {i:np.array([float(ball(s)) for s in xyz]) for i,xyz in points.items()}
        xy = {i:(q@right,q@up) for i,q in p.items()}
        ctr = np.mean(list(p.values()),axis=0)
        floor = set(rings[0])
        assert len(floor)==20
        counts = {'triangle':0,'Z':0}
        for f in rings:
            if set(f)==floor:
                label = 'base'
            elif floor.intersection(f):
                label = {3:'triangle',4:'Z'}[len(f)]
                counts[label] += 1
            else:
                label = 'cap'
            pts = [p[i] for i in f]
            n = norm(np.cross(pts[1]-pts[0],pts[2]-pts[0]))
            if n@(pts[0]-ctr)<0:
                n = -n
            if n@eye<=0:
                continue
            color = (.78+.22*max(0,n@light))*np.array(to_rgb(COLORS[label]))
            ax.add_patch(Polygon([xy[i] for i in f],closed=True,facecolor=color,
                                 edgecolor='#304654',lw=.75,joinstyle='round'))
        assert counts=={'triangle':10,'Z':10}
        ax.set(xlim=(-1.78,1.78),ylim=(-.45,1.98),aspect='equal')
        ax.axis('off')
        ax.set_title(title,fontsize=10.8,color='#223a47',weight='semibold',pad=3)
    labels = [('base','20-gon'),('triangle','Collar triangle'),('Z','Collar trapezoid'),('cap','Upper cap')]
    fig.legend(handles=[Patch(facecolor=COLORS[k],edgecolor='#405464',linewidth=.7,label=l) for k,l in labels],
               loc='lower center',ncol=4,frameon=False,fontsize=8,handlelength=1.3,columnspacing=1.8)
    for kind in ('pdf','png'):
        fig.savefig(OUT/f'parquet-c20-cap-examples.{kind}',bbox_inches='tight',pad_inches=.09,dpi=195)
    plt.close(fig)


if __name__=='__main__':
    with ctx.workprec(160):
        draw()
