"""Two orthographic projections of the certified all-triangle dimer realization."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon,Patch
import numpy as np
from parquet_hp_outer import ball
from parquet_sixty_q27_exact_read import read_exact
from parquet_z_3344_paired_anchors import load
from parquet_z_trivalent_totals import OUT

COLORS={'Octagon':'#3D83AB','Triangles':'#E1BB70','Squares':'#7AAB99',
        'Trapezoids':'#CC8068'}
def kind(w):
    if len(set(w))>1:return 'Trapezoids'
    return {3:'Triangles',4:'Squares',8:'Octagon'}[w[0]]

def projection(ax,pts,fs,view):
    view=np.array(view,dtype=float);view/=np.linalg.norm(view)
    side=np.cross([0,0,1],view);side/=np.linalg.norm(side)
    up=np.cross(view,side)
    screen=np.array([pts@side,pts@up]).T;ctr=pts.mean(axis=0)
    light=np.array([-.2,-.45,.9]);light/=np.linalg.norm(light)
    for r,w in fs:
        pp=pts[r];n=np.cross(pp[1]-pp[0],pp[2]-pp[0]);n/=np.linalg.norm(n)
        if (pp[0]-ctr)@n<0:n=-n
        if n@view < 0:continue
        color=np.array(matplotlib.colors.to_rgb(COLORS[kind(w)]))
        lum=.78+.22*((n@light+1)/2)
        ax.add_patch(Polygon(screen[r],facecolor=color*lum,edgecolor='#2B3538',
                            linewidth=.78,joinstyle='round',antialiased=True))
    mn=screen.min(axis=0);mx=screen.max(axis=0);mid=(mx+mn)/2
    width=max((mx-mn)[0]*1.085,(mx-mn)[1]*1.085*1.26)
    ax.set_xlim(mid[0]-width/2,mid[0]+width/2)
    ax.set_ylim(mid[1]-width/2/1.26,mid[1]+width/2/1.26)
    ax.set_aspect('equal');ax.axis('off')

def run():
    fig,axes=plt.subplots(1,2,figsize=(8.25,3.72))
    fig.subplots_adjust(left=.016,right=.985,bottom=.18,top=.88,wspace=.035)
    for ax,part,title,view in zip(axes,('square','square-opened'),
            ('Four triangular panels · square cap','Four trapezoidal panels · octagonal cap'),
            ((2,-3,1.75),(2,-3,1.7))):
        m,=load(OUT/f'parquet-c8-dimer-{part}.json.gz')['models'].values()
        pts=np.array([[float(ball(read_exact(a))) for a in p] for p in m['vertices']])
        projection(ax,pts,m['faces'],view)
        ax.set_title(title,fontsize=10.8,fontweight='normal',color='#243538',pad=5)
    handles=[Patch(facecolor=c,edgecolor='#394348',linewidth=.6,label=k) for k,c in COLORS.items()]
    fig.legend(handles=handles,loc='lower center',ncol=4,fontsize=10,frameon=False,
               bbox_to_anchor=(.5,.025),handlelength=1.15,columnspacing=1.8)
    for ext in ('pdf','png'):
        fig.savefig(OUT/f'parquet-c8-dimer-closures.{ext}',dpi=220,facecolor='white',
                    metadata={'Title':'The two isolated octagonal dimer closures'} if ext=='pdf' else None)
    plt.close(fig)

if __name__=='__main__':run()
