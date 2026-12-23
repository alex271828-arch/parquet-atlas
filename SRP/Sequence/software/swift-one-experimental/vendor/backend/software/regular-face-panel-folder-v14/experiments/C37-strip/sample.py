"""Sample proper seven-bar strips from a face list to discover potential chord restrictions."""
from pathlib import Path
from collections import Counter
from itertools import product
import json,sys
import numpy as np
from scipy.spatial import ConvexHull, Delaunay
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent
V14=HERE.parents[1]
A=V14.parent/'regular-face-fold-intersections-v12/experiments/pentagon-assembly'
sys.path.insert(0,str(A));sys.path.insert(0,str(A/'release'))
from strips import configure,run_strip,lift,Undefined
from importlib.util import spec_from_file_location,module_from_spec
sp=spec_from_file_location("strip_match",A/"release/recognize.py");mod=module_from_spec(sp);sp.loader.exec_module(mod);matches=mod.matches

def exposed(P):
    try:return len(ConvexHull(np.array(list(P.values()))).vertices)==len(P)
    except Exception:return False

def chart(fs):
    patches,cs=configure(fs)
    template={int(k):v for k,v in json.loads((A/'release/template.json').read_text()).items()}
    for entry in matches(template,fs):
        vm=entry['vertices']
        for s in cs:
            if (s['A'],s['B'],s['i'],s['j'],s['k'])==(vm[8],vm[29],vm[17],vm[24],vm[23]):
                return s,vm
    raise ValueError('No oriented seven-bar strip')

def sample(fs):
    s,m=chart(fs)
    out=[]
    for u in sorted(set([*np.linspace(.18,.65,24),*np.geomspace(.03,6,12),.375])):
        for w in product((-1,1),repeat=3):
            old=None
            for angle in np.linspace(-np.pi+.000001,np.pi-.000001,216):
                t=np.tan(angle/2)
                try:current=run_strip(s,u,t,w)[0]
                except (Undefined,ValueError,ZeroDivisionError):old=None;continue
                if old and old[1]*current<0:
                    try:
                        t0=brentq(lambda x:run_strip(s,u,x,w)[0],old[0],t,xtol=1e-13)
                        _,other,P=run_strip(s,u,t0,w)
                    except (Undefined,ValueError,ZeroDivisionError):old=(t,current);continue
                    if other and other>0 and exposed(P):
                        for ext in product((-1,1),repeat=4):
                            X=dict(P)
                            try:
                                for z,cs,sign in zip((18,28,19,22),((10,5,25),(23,15,34),(25,18,31),(15,14,28)),ext):
                                    X[m[z]]=lift(*(X[m[i]] for i in cs),1,1,1,sign)
                            except (Undefined,ValueError,ZeroDivisionError):continue
                            if exposed(X):
                                out.append(dict(u=float(u),t=t0,w=w,ext=ext,pose={str(v):list(map(float,q)) for v,q in X.items()}))
                old=(t,current)
    return dict(scope='Nonexhaustive sample for selecting necessary conditions; absence is not inferred.',chart=s,vm=m,samples=out)

if __name__=='__main__':
    fs=json.load(open(V14/'runs/C37/input.json'))['faces'];doc=sample(fs)
    (HERE/'samples.json').write_text(json.dumps(doc)+'\n')
    print('samples',len(doc['samples']),doc['chart']['A'],doc['chart']['B'])
