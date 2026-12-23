"""Exhaust the signed placements over two rigid rings with an alternating triangular belt."""

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog
from flint import arb, ctx

OUTPUTS=Path(__file__).resolve().parents[2]
for lib in ('regular-face-algebraic-v10/frames',
            'regular-face-algebraic-v10/ring','regular-face-algebraic-v10/distances'):
    sys.path.append(str(OUTPUTS/lib))

from ring_backend import exact_points, metric_from_points, load_checkpoint, state_digest
from construct_body import _transformed_ring
from docking import dock_constants
from algebraic import A, chord, cross, dot, norm, sine, solve, sub
from radial import certify_geometry
from universal_exact.model import orient


def _reference(faces,plan):
    """Construct one signed registration to generate the other ring and pole images."""
    n=len(plan['belt']['anchor_order'])
    radius,_,height,negative_height_sq=dock_constants(n)
    phases=[plan['belt']['anchor_order'],plan['belt']['second_order']]
    caps=[]
    for k,ring in enumerate(plan['rings']):
        rim={}
        for j,v in enumerate(phases[k]):
            angle=(2*j+k)*arb.pi()/n
            rim[v]=[radius*angle.cos(),radius*angle.sin(),k*height]
        _,cap,field=_transformed_ring(ring['vertices'],rim,2*k-1,k*height)
        cap.update(belt_order=phases[k],phase_numerator=k,pole=ring['pole'])
        caps.append(cap)
    recipe=dict(n=n,caps=caps,field={k:v for k,v in field.items() if k!='embedding'})
    base=exact_points(recipe)
    if set(base)!={v for f in faces for v in f}:raise ValueError('Incomplete ring registration')
    return base,recipe,dict(outer_cycle_length=n,height=str(height),opposite_phase_height_squared=str(negative_height_sq))


def _cap_options(base,recipe):
    options=[]
    for cap in recipe['caps']:
        ring_labels=[int(v) for v in cap['source_coordinates']]
        rim_z=base[cap['belt_order'][0]][2]
        inner=cap['inner_order']
        rho=A(1)/(2*sine(1,len(inner)))
        lift=(1-rho*rho).sqrt()
        choices={}
        for ring_side in (1,-1):
            points={v:(base[v][0],base[v][1],rim_z+ring_side*(base[v][2]-rim_z))
                    for v in ring_labels}
            center=tuple(sum((points[v][i] for v in inner),A(0))/len(inner) for i in range(3))
            if any(points[v][2]!=center[2] or norm(sub(points[v],center))!=rho*rho for v in inner):
                raise ArithmeticError('Polar sphere center or radius is not the regular-pentagon circumcenter')
            for pole_side in (1,-1):
                pole=(center[0],center[1],center[2]+pole_side*cap['outward_vertical_sign']*lift)
                choices[ring_side,pole_side]={**points,cap['pole']:pole}
        options.append(choices)
    return options


def _closed_kernel_obstruction(rows,orientation):
    """Positive weighted sum of face halfspaces gives the impossible 0 <= negative."""
    equations=[[A(1),*(orientation*x for x in n),orientation*b] for n,b in rows]
    coeff=np.array([[float(x) for x in row] for row in equations])
    target=[1,0,0,0]
    lp=linprog(coeff[:,4],A_eq=coeff[:,:4].T,b_eq=target,bounds=(0,None),method='highs')
    if not lp.success or lp.fun>=0:return None
    support=[i for i,w in enumerate(lp.x) if w>1.e-10]
    if not 1<=len(support)<=4:return None
    for pivots in combinations(range(4),len(support)):
        mat=[[equations[i][j] for i in support] for j in pivots]
        try:weights=solve(mat,[A(target[j]) for j in pivots])
        except ZeroDivisionError:continue
        total=[sum((w*equations[i][j] for w,i in zip(weights,support)),A(0)) for j in range(5)]
        if (all(w.sign()>=0 for w in weights) and total[:4]==target and total[4].sign()<0):
            return dict(orientation=orientation,faces=support,weights_exact=[w.text() for w in weights],
                        weighted_offset_exact=total[4].text())
    return None


def _coordinate_balls(points):
    # Only propose dyadic endpoints numerically. Both enclosure inequalities are exact.
    result={}
    for v,p in points.items():
        row=[]
        for a in p:
            center=Fraction.from_float(float(a));radius=Fraction(1,1<<42)
            while (a-A(center-radius)).sign()<0 or (A(center+radius)-a).sign()<0:
                radius*=2
            middle=arb(center.numerator)/center.denominator
            row.append(arb(middle,arb(radius.numerator)/radius.denominator))
        result[v]=row
    return result


def enumerate_docks(faces,plan,*,checkpoint=None,need_metrics=True):
    """Return the bodies, requested exact metrics and a disposition for all signed assemblies."""
    from exact import atomic_json
    faces=orient(faces)
    source=tuple(product((1,-1),repeat=4))
    with ctx.workprec(256):
        saved=load_checkpoint(checkpoint) if checkpoint else None
        if saved:
            if saved['oriented_faces']!=faces:
                raise ValueError('Ring checkpoint belongs to different faces')
            recipe=saved['reference_registration'];docking=saved['docking']
            base=exact_points(recipe)
        else:
            base,recipe,docking=_reference(faces,plan)
        options=_cap_options(base,recipe)

        def new_branch(signs):
            return dict(ring_sides=[signs[0],signs[2]],pole_sides=[signs[1],signs[3]],status='open')
        branches=[new_branch(signs) for signs in source] if not saved else saved['branches']
        items=[] if not saved else saved['items']
        if len(branches)!=len(source) or any((r['ring_sides'],r['pole_sides'])!=
                (new_branch(s)['ring_sides'],new_branch(s)['pole_sides']) for r,s in zip(branches,source)):
            raise ValueError('Invalid signed ring checkpoint')
        def commit():
            if checkpoint is not None:
                data=dict(oriented_faces=faces,reference_registration=recipe,docking=docking,
                          branches=branches,items=items,classification_status='provisional',
                          independent_certificate_replay=False)
                atomic_json(checkpoint,dict(data=data,sha256=state_digest(data)))
        if not saved:commit()
        matrices=[];cache={}
        for index,signs in enumerate(source):
            record=branches[index]
            if record['status'] in ('excluded','admissible'):continue
            points={**options[0][signs[:2]],**options[1][signs[2:]]}
            for f in faces:
                for i,v in enumerate(f):
                    for j,w in enumerate(f[:i]):
                        if norm(sub(points[v],points[w]))!=chord(len(f),i-j):
                            raise ArithmeticError('Exact face chord mismatch')
            balls=_coordinate_balls(points)
            geometry=certify_geometry(faces,balls,require_exposed=False)
            if not geometry['geometry_certified']:
                rows=[]
                for f in faces:
                    a,b,c=(points[i] for i in f[:3])
                    normal=cross(sub(b,a),sub(c,a));rows.append((normal,dot(normal,a)))
                obstructions=[_closed_kernel_obstruction(rows,o) for o in (1,-1)]
                if all(obstructions):
                    record.update(status='excluded',reason='no_closed_star_kernel',obstructions=obstructions)
                    commit()
                    continue
                from .fixed_pose import classify_pose
                geometry=classify_pose(faces,points)
                if geometry['status']!='admissible':
                    record.update(status=geometry['status'],fixed_pose=geometry)
                    commit()
                    continue
            branch={k:record[k] for k in ('ring_sides','pole_sides')}
            items.append(dict(status='admissible',positive_certified=True,metric_existence_proved=True,
                              geometry=geometry,branch=branch,input_vertices=len(points),input_faces=len(faces),
                              coordinates_approx={str(v):[float(a) for a in p] for v,p in points.items()},
                              coordinates_exact={str(v):[a.text() for a in p] for v,p in points.items()}))
            record.update(status='admissible',labeled_body_index=len(items)-1)
            commit()
        if need_metrics:
            for item in items:
                branch=item['branch'];signs=list(zip(branch['ring_sides'],branch['pole_sides']))
                points={**options[0][signs[0]],**options[1][signs[1]]}
                matrices.append(metric_from_points(points,item['coordinates_exact'],cache))
        ledger=dict(global_search_complete=all(r['status']!='open' for r in branches),
                    docking=docking,reference_registration=recipe,oriented_faces=faces,branches=branches,
                    signed_combinations=len(branches),construction_count=len(items),
                    classification_status='provisional', independent_certificate_replay=False)
        return items,matrices,ledger
