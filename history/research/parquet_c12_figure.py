"""Construct three exact pass 12 witnesses and project their visible facets."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import Patch, Polygon
import numpy as np

from parquet_c20_collar import code, collar_frame, cut_antiprism, edges, unit
from parquet_f_cap_witnesses import add, cross, dot, scale, sub
from parquet_gj_angle_checks import c
from parquet_hp_outer import ball
from parquet_mixed_chains import REAL
from parquet_z_trivalent_totals import OUT, read


def witness(letters):
    zero, one = REAL(0), REAL(1)
    half = one/2
    root3 = REAL(3).sqrt()
    normal = (zero,zero,one)
    directions = []
    direction = (one,zero,zero)
    for _ in range(6):
        directions.append(direction)
        x,y,z = direction
        direction = (half*(x-root3*y), half*(root3*x+y), z)
    # Opposite sides of the seam are equal; each positive increment opens
    # the corresponding upper triangular panel into a genuine trapezoid.
    lengths = [one]*6
    for i,letter in enumerate(letters):
        if letter=='Z':
            lengths[2*i] = lengths[(2*i+3)%6] = one+half
    rim = tuple(range(6))
    points = {}
    v = (zero,zero,zero)
    for j in rim:
        points[j] = v
        v = add(v,scale(directions[j],lengths[j]))
    assert v==(zero,zero,zero)

    top_nodes, top_word, over, cap = [], [], {}, []
    for i in (0,2,4):
        u = directions[i]
        rise = add(scale(cross(normal,u),half/root3), scale(normal,(REAL(2)/3).sqrt()))
        left  = add(points[i],add(scale(u,half),rise))
        right = add(points[i+1],sub(rise,scale(u,half)))
        a = over[i] = len(points)
        points[a] = left
        if letters[i//2]=='T':
            assert left==right
            over[i+1] = a
            cap.append(((i,i+1,a),(3,3,3)))
            top_nodes.append(a)
            top_word.append(3)
        else:
            b = over[i+1] = len(points)
            assert left!=right
            points[b] = right
            cap.append(((i,i+1,b,a),(3,3,6,6)))
            top_nodes.extend((a,b))
            top_word.extend((6,6))
    top = tuple(top_nodes)
    cap.append((top,tuple(top_word)))
    for i in (1,3,5):
        j = (i+1)%6
        cap.append(((i,j,over[j],over[i]),(4,4,4,4)))

    faces = cut_antiprism(cap,rim)
    floor = faces[-1][0]
    q,h = collar_frame(6)
    for i,(a,b) in enumerate(edges(rim)):
        u = directions[i]
        down = sub(scale(cross(u,normal),q),scale(normal,h))
        points[floor[2*i]] = add(points[a],scale(add(down,scale(u,half)),half))
        points[floor[2*i+1]] = add(points[b],scale(sub(down,scale(u,half)),half))

    for ring,word in faces:
        a,b,d = [points[v] for v in ring[:3]]
        n = cross(sub(b,a),sub(d,b))
        assert all(dot(n,sub(points[v],a))==0 for v in ring)
        off = {REAL.cmp(dot(n,sub(p,a)),0) for v,p in points.items() if v not in ring}
        assert off in ({1},{-1})
        for j,v in enumerate(ring):
            l = unit(sub(points[ring[j-1]],points[v]))
            r = unit(sub(points[ring[(j+1)%len(ring)]],points[v]))
            assert dot(l,r)==c(word[j])
    return points,faces,top,floor


def draw():
    angles = [('TTT','Triangular top'),('ZTT','Trapezoidal top'),('ZZZ','Hexagonal top')]
    models = read('parquet-c12-direct-caps.json')['models']
    eye = np.array((.75,-1.,.82))
    eye /= np.linalg.norm(eye)
    right = np.cross((0,0,1),eye)
    right /= np.linalg.norm(right)
    up = np.cross(eye,right)
    light = eye-.45*right+.4*up
    light /= np.linalg.norm(light)
    palette = {'T':'#ffd697','Z':'#e99a4d','cap':'#418b8e','top':'#99d0c9','floor':'#9caac5'}
    fig,axes=plt.subplots(1,3,figsize=(8.5,2.9))
    fig.subplots_adjust(left=.012,right=.988,top=.86,bottom=.19,wspace=.035)
    for (letters,title),ax in zip(angles,axes):
        exact,faces,top,floor = witness(letters)
        assert code(faces) in models
        pts = {i:np.array([float(ball(x)) for x in v]) for i,v in exact.items()}
        center = np.mean(list(pts.values()),axis=0)
        proj = {v:np.array((p@right,p@up)) for v,p in pts.items()}
        for ring,_ in faces:
            vs = np.array([pts[v] for v in ring])
            n = np.cross(vs[1]-vs[0],vs[2]-vs[0])
            if np.dot(n,center-vs[0])>0: n = -n
            n /= np.linalg.norm(n)
            if np.dot(n,eye)<=0: continue
            if ring==top:
                key='top'
            elif ring==floor:
                key='floor'
            elif set(ring).intersection(floor):
                key='T' if len(ring)==3 else 'Z'
            else:
                key='cap'
            rgb=np.array(to_rgb(palette[key]))*(.8+.2*max(0.,n@light))
            ax.add_patch(Polygon([proj[v] for v in ring],facecolor=rgb,edgecolor='#274550',lw=.8))
        xs,ys = np.array(list(proj.values())).T
        ax.set(xlim=(xs.min()-.05,xs.max()+.05),ylim=(ys.min()-.07,ys.max()+.07),aspect='equal')
        ax.set_title(title,fontsize=11,color='#224353',pad=5)
        ax.axis('off')
    fig.legend([Patch(facecolor=palette[k],edgecolor='#405464',linewidth=.6) for k in ('T','Z','cap','top')],
               ('Collar triangle','Collar trapezoid','Cap sides','Top face'),ncol=4,loc='lower center',
               frameon=False,fontsize=8.5,columnspacing=1.5,handlelength=1.25)
    for ext in ('pdf','png'):
        fig.savefig(OUT/f'parquet-c12-examples.{ext}',bbox_inches='tight',pad_inches=.08,dpi=195)
    plt.close(fig)


if __name__=='__main__':
    draw()
