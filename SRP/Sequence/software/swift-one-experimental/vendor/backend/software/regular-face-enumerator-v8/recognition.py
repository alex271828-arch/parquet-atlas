"""Refine full metric proposals and recognize algebraic Gram coordinates.

Recognition proposes an exact body. Every prescribed face chord is then checked
in its number field before any positive existence claim is made.
"""
from functools import lru_cache
from itertools import combinations
import importlib.util
from pathlib import Path
import sys

import mpmath as mp
import numpy as np
from scipy.linalg import qr
import sympy as sp
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent


def metric_model(faces):
    path = HERE.parent / 'srp-projection-experiment/endpoints.py'
    spec = importlib.util.spec_from_file_location('v8_metric_model', path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.build(faces)


def refine(faces, proposal, digits=160):
    """High precision proposals only. No existence inference is made here."""
    model = metric_model(faces)
    n = model['n']
    labels = model['labels']
    source = {v: np.asarray(p, float) for v, p in zip(proposal['labels'], proposal['coordinates'])}
    a, b, c = model['anchor'][0], model['anchor'][1], model['anchor'][-1]
    u, v = source[b]-source[a], source[c]-source[a]
    normal = np.cross(u, v)
    normal /= np.linalg.norm(normal)
    basis = np.column_stack((u, v, normal))
    numeric = np.array([np.linalg.solve(basis, source[k]-source[a]) for k in model['free_labels']]).ravel()
    with mp.workdps(digits):
        @lru_cache(None)
        def value(text):
            return mp.mpf(str(sp.sympify(text).evalf(digits+5)))
        q = value(model['basis_dot'])
        if model['coordinate_map'] is None:
            back = mp.eye(n)
            constant = mp.zeros(n, 1)
        else:
            rows = model['coordinate_map']
            back = mp.matrix([[value(t) for t in row[1:]] for row in rows])
            constant = mp.matrix([value(row[0]) for row in rows])
        approx = np.linalg.lstsq(np.array(back.tolist(), float), numeric-np.array(list(constant), float), rcond=None)[0]
        x = mp.matrix(list(map(str, approx)))
        terms = []
        for constraint in model['constraints']:
            row = list(map(value, constraint['offset_weight']))
            offsets = [row[j]+sum(row[3+k]*constant[3*k+j] for k in range(len(row)-3)) for j in range(3)]
            weights = [[sum(row[3+k]*back[3*k+j,h] for k in range(len(row)-3)) for h in range(n)] for j in range(3)]
            terms.append((mp.matrix(offsets), mp.matrix(weights), value(constraint['length2'])))
        def evaluate(x):
            f, jac = [], []
            for offset, weight, length in terms:
                t = offset + weight*x
                f.append(t[0]*t[0]+t[1]*t[1]+t[2]*t[2]+2*q*t[0]*t[1]-length)
                dual = [t[0]+q*t[1], t[1]+q*t[0], t[2]]
                jac.append([2*sum(dual[j]*weight[j,k] for j in range(3)) for k in range(n)])
            return mp.matrix(f), mp.matrix(jac)
        f, jac = evaluate(x)
        _, r, piv = qr(np.array(jac.tolist(), float).T, mode='economic', pivoting=True)
        if n and np.min(np.abs(np.diag(r)[:n])) < 1e-10:
            raise ValueError('Proposal is singular in this metric model')
        selected = list(map(int,piv[:n]))
        for _ in range(10):
            f, jac = evaluate(x)
            step = mp.lu_solve(mp.matrix([[jac[i,j] for j in range(n)] for i in selected]), mp.matrix([f[i] for i in selected]))
            x -= step
            if max(map(abs, step), default=mp.mpf(0)) < mp.mpf(10)**(-digits+20):
                break
        f, jac = evaluate(x)
        error = max(map(abs, f), default=mp.mpf(0))
        if error > mp.mpf(10)**(-digits+30):
            raise ValueError('Refined subset does not satisfy all metric equations numerically')
        free = constant+back*x
        points = []
        for row in model['vertex_rows']:
            w = list(map(value, row))
            points.append([w[j]+sum(w[3+k]*free[3*k+j] for k in range(len(w)-3)) for j in range(3)])
        return model, [[mp.nstr(t,digits) for t in row] for row in points], mp.nstr(error,8)


def recognize(faces, proposal, digits=160, max_coefficient=10000000000):
    model, raw, residual = refine(faces, proposal, digits)
    labels = model['labels']
    with mp.workdps(digits):
        points = [list(map(mp.mpf,row)) for row in raw]
        q = mp.mpf(str(sp.sympify(model['basis_dot']).evalf(digits)))
        def metric(a,b):
            return sum(u*v for u,v in zip(a,b))+q*(a[0]*b[1]+a[1]*b[0])
        origin = points[0]
        offsets = [[x-y for x,y in zip(p,origin)] for p in points]
        physical = np.array([[float(p[0]+q*p[1]),float(mp.sqrt(1-q*q)*p[1]),float(p[2])] for p in offsets])
        first = int(np.argmax(np.linalg.norm(physical,axis=1)))
        second = int(np.argmax(np.linalg.norm(np.cross(physical[first],physical),axis=1)))
        third = int(np.argmax(abs(physical@np.cross(physical[first],physical[second]))))
        frame = [first,second,third]
        dots = [[metric(p,offsets[k]) for k in frame] for p in offsets]
        extensions = [[], [sp.sqrt(5)]]
        # Find a primitive generator from the first dot-coordinate outside the
        # face field. Its polynomial and every subsequent coordinate identity
        # are only proposals until the exact all-chord check succeeds.
        candidate = None
        for row in dots:
            for t in row:
                if abs(t) < mp.mpf(10)**(-digits+30):
                    continue
                rel = mp.pslq(mp.matrix([1, mp.sqrt(5), t]),
                              tol=mp.mpf(10)**(-digits+25), maxcoeff=10000, maxsteps=1000)
                if rel is None or not rel[-1]:
                    candidate = t
                    break
            if candidate is not None:
                break
        if candidate is not None:
            symbol = sp.Symbol('t')
            for degree in (2, 3, 4, 6, 8, 10, 12):
                coefficients = mp.pslq(mp.matrix([candidate**i for i in range(degree+1)]),
                                      tol=mp.mpf(10)**(-digits+25), maxcoeff=10**9, maxsteps=4000)
                if not coefficients:
                    continue
                polynomial = sp.Poly(sum(c*symbol**i for i,c in enumerate(coefficients)), symbol)
                for index, ((lo, hi), multiplicity) in enumerate(polynomial.intervals(eps=sp.Rational(1,10**(digits-30)))):
                    margin = mp.mpf(10)**(-digits+25)
                    if mp.mpf(str(sp.N(lo,digits))) - margin <= candidate <= mp.mpf(str(sp.N(hi,digits))) + margin:
                        extensions.append([sp.CRootOf(polynomial,index)])
                        break
                break
        for extension in extensions:
            field = sp.QQ.algebraic_field(*extension) if extension else sp.QQ
            alpha = field.ext.as_expr() if extension else sp.Integer(0)
            degree = field.mod.degree() if extension else 1
            algebraic_basis = [alpha**k for k in range(degree)]
            numeric_basis = [mp.mpf(str(t.evalf(digits+5))) for t in algebraic_basis]
            exact = []
            failed = False
            for row in dots:
                values = []
                for t in row:
                    if abs(t) < mp.mpf(10)**(-digits+30):
                        values.append(field.zero)
                        continue
                    rel = mp.pslq(mp.matrix(numeric_basis+[t]),tol=mp.mpf(10)**(-digits+30),
                                  maxcoeff=max_coefficient,maxsteps=4000)
                    if rel is None or not rel[-1]:
                        failed = True
                        break
                    coefficients = [sp.QQ(-r,rel[-1]) for r in reversed(rel[:-1])]
                    values.append(field(coefficients) if extension else coefficients[-1])
                if failed:break
                exact.append(values)
            if failed:continue
            G = [exact[k] for k in frame]
            if any(G[i][j]!=G[j][i] for i in range(3) for j in range(3)):
                continue
            matrix = DomainMatrix(G,(3,3),field)
            if not matrix.det():continue
            inverse = matrix.inv().to_list()
            index = {v:i for i,v in enumerate(labels)}
            @lru_cache(None)
            def chord(size, gap):
                return field.from_sympy(sp.simplify((1-sp.cos(2*sp.pi*gap/size))/(1-sp.cos(2*sp.pi/size))))
            good = True
            for face in faces:
                for i,j in combinations(range(len(face)),2):
                    delta = [u-v for u,v in zip(exact[index[face[i]]],exact[index[face[j]]])]
                    squared = sum((delta[k]*sum((inverse[k][h]*delta[h] for h in range(3)),field.zero) for k in range(3)),field.zero)
                    target = chord(len(face), j-i)
                    if squared != target:
                        good = False
                        break
                if not good:break
            if not good:continue
            # Positive definiteness supplies a genuine Euclidean realization.
            minors = [G[0][0],G[0][0]*G[1][1]-G[0][1]**2,matrix.det()]
            from flint import arb, ctx
            ctx.prec = 384
            symbol = sp.Symbol('t')
            polynomial = sp.Poly(sp.minpoly(alpha,symbol),symbol)
            options = polynomial.intervals(eps=sp.Rational(1,10**100))
            midpoint = mp.mpf(str(alpha.evalf(digits)))
            interval = next((ab for ab,_ in options if mp.mpf(str(sp.N(ab[0],digits))) <= midpoint <= mp.mpf(str(sp.N(ab[1],digits)))), None)
            if interval is None:
                continue
            lo,hi = map(str,interval)
            root_ball = (arb(lo)+arb(hi))/2 + arb(0,(arb(hi)-arb(lo))/2)
            def coeffs(value):
                return list(reversed(value.to_list())) if extension else [value]
            def ball(value):
                result = arb(0)
                for coefficient in reversed(coeffs(value)):
                    result = result*root_ball + arb(str(coefficient))
                return result
            if any(not ball(t)>0 for t in minors):
                continue
            encode = lambda t: str(field.to_sympy(t))
            return dict(metric_existence_proved=True, labels=labels,origin=labels[0],frame=[labels[k] for k in frame],
                        field_generator=str(alpha), field_polynomial=[str(t) for t in reversed(polynomial.all_coeffs())],
                        field_interval=[lo,hi], anchor_gram_coefficients=[[[str(t) for t in coeffs(v)] for v in row] for row in G],
                        vertex_dot_coordinate_coefficients=[[[str(t) for t in coeffs(v)] for v in row] for row in exact],
                        anchor_gram=[[encode(t) for t in row] for row in G],
                        vertex_dot_coordinates=[[encode(t) for t in row] for row in exact],
                        numerical_refinement_residual=residual,coordinate_convention='dot products with three anchor vectors',
                        global_complete=False)
    return dict(metric_existence_proved=False, reason='No exact field recognition found', numerical_refinement_residual=residual)


if __name__ == '__main__':
    import argparse,json,time
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path);p.add_argument('proposals',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--index',type=int,default=0)
    args=p.parse_args();start=time.monotonic()
    data=json.loads(args.input.read_text());proposals=json.loads(args.proposals.read_text())['proposals']
    result=recognize(data['faces'],proposals[args.index]);result['seconds']=time.monotonic()-start
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(result.get('metric_existence_proved'),result['seconds'])
