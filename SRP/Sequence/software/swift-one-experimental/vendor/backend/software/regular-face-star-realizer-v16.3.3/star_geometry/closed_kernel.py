"""Enumerate properly embedded unit regular-panel spheres with nonempty visibility kernel."""
from itertools import combinations
from pathlib import Path
import sys

OUTPUTS = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(OUTPUTS / 'regular-face-enumerator-v8'))
from exact import z
from universal_exact.model import cross, dot, sub, variables

SCOPE = 'properly_embedded_closed_star_kernel_v16'


class ClosedStar:
    """The shared-face separators and the ordinary closed kernel suffice without exposure."""
    def __init__(self, faces, points):
        self.center = variables('visibility_center')
        self.margins = []
        volume_terms = []
        for f in faces:
            a,b,c = (points[i] for i in f[:3])
            normal = cross(sub(b,a), sub(c,a))
            self.margins.append(dot(normal, sub(a,self.center)))
            for i in range(1,len(f)-1):
                volume_terms.append(dot(a, cross(points[f[i]],points[f[i+1]])))
        self.volume6 = sum(volume_terms)
        self.constraints = [self.volume6 > 0, *[m >= 0 for m in self.margins]]
        self.planes = []
        for (i,f),(j,g) in combinations(enumerate(faces),2):
            shared = sorted(set(f).intersection(g))
            if len(shared)>2 or (len(shared)==2 and any(
                (h.index(shared[0])-h.index(shared[1]))%len(h) not in (1,len(h)-1)
                for h in (f,g))):
                self.constraints.append(z.BoolVal(False))
                continue
            normal = variables(f'sep{i}_{j}')
            offset = dot(normal,points[shared[0]]) if shared else z.Real(f'offset{i}_{j}')
            self.constraints.extend(dot(normal,points[v])==offset for v in shared[1:])
            self.constraints.extend(dot(normal,points[v])>=offset+1 for v in f if v not in shared)
            self.constraints.extend(dot(normal,points[v])<=offset-1 for v in g if v not in shared)
            self.planes.append((i,j,normal,offset))

    def evidence(self, model):
        def value(x):
            return z.simplify(model.eval(x, model_completion=True)).sexpr()
        if not all(z.is_true(z.simplify(model.eval(c, model_completion=True)))
                   for c in self.constraints):
            raise ArithmeticError('Cartesian witness fails exact geometric constraints')
        return dict(visibility_center=[value(x) for x in self.center],
                    face_margins=[value(m) for m in self.margins],
                    signed_volume_times_six=value(self.volume6),
                    face_pair_separators=[dict(faces=[i,j],normal=[value(x) for x in n],
                                               offset=value(d)) for i,j,n,d in self.planes])
