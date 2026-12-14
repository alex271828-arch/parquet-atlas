"""Reproduce the two orthographic views of the seven-pentagon witness."""
from sharp import V, faces, K
from math import sin,cos,radians
from pathlib import Path
import numpy as np

points = {v: np.array([float(K.to_sympy(a)) for a in t]) * [1,sin(radians(36)),1] for v,t in V.items()}
palette={'333':'TEAL','3636':'WARM','3366':'INK','55555':'GOLD'}
def view(az,el):
    a,e=map(radians,(az,el))
    up=np.array([-sin(e)*cos(a),-sin(e)*sin(a),cos(e)])
    right=np.array([-sin(a),cos(a),0.])
    eye=np.cross(right,up)
    def screen(v):
        p=points[v]
        return f'({right@p:.5f},{up@p:.5f})'
    printline=[r'\begin{tikzpicture}[line join=round,scale=1.46]']
    for w,vs in faces:
        x,y,z=map(points.get,vs[:3])
        n=np.cross(y-x,z-x)
        if n@x<0: n=-n
        n/=np.linalg.norm(n)
        if n@eye<0: continue
        light=n@np.array([-.42,-.46,.76])
        tone=round(66-22*light)
        printline.append(r'\filldraw[draw=INK!70!black,line width=.55pt,fill='+palette[w]+'!'+str(tone)+']'+'--'.join(map(screen,vs))+'--cycle;')
    return '\n'.join(printline+[r'\end{tikzpicture}'])
Path(__file__).with_name("views.tex").write_text(view(-48,32)+r'\hspace{.6cm}'+'\n'+view(-68,-27)+'\n')

