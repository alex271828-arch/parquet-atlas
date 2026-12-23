"""Exact construction of the two uniform t=±1 pentagon rings over Q(cos(pi/10)).

This computation reconstructs each labeled panel and verifies all pairwise
chords of its boundary cycles. It does not assume that arbitrary rings are
uniform. Ring exhaustion belongs to the separate closure calculation.
"""
import argparse
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import sys
from time import monotonic

from flint import arb,fmpq,fmpq_poly
from pole_projection import sub,require_reference

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'ring'))
from ring import rings
from exact_model import get_field


def construction(rows, sign):
    K=get_field((5,10,20));phi=K.one+K.u[5];b=K.u[20]/2;a=-(phi-K.one)/2
    h=phi/2;s=K.one*sign
    def vec(*c):return [K.reduce(x*K.one) for x in c]
    def matvec(mat,p):return vec(*(sum(x*y for x,y in zip(row,p)) for row in mat))
    def inner(x,y):return K.reduce(sum(a*b for a,b in zip(x,y)))
    def square_distance(x,y):return inner(sub(x,y),sub(x,y))
    # Label order left contact, inner vertex, right contact, outer vertex 1, outer vertex 2.
    # The initial regular pentagon has its sector at the origin centered on the +x axis.
    base=[vec(0,0,0),vec(b*(phi-1),h,0),vec(phi*b,K.one/2,0),vec(phi*b,-K.one/2,0),vec(b*(phi-1),-h,0)]
    g=vec(a,b,0); left_to_right=base[2]
    G=[vec(*(2*g[i]*g[j]-(1 if i==j else 0) for j in range(3))) for i in range(3)]
    phase=K.inv(K.reduce(1+phi*phi));co=K.reduce((1-phi*phi)*phase);si=K.reduce(2*s*phi*phase)
    R=[vec(co,0,si),vec(0,1,0),vec(-si,0,co)]
    def step(p):return vec(*(x+y for x,y in zip(matvec(G,matvec(R,p)),left_to_right)))
    def equality(c):
        if not c:raise ArithmeticError('Exact uniform ring identity failed')
    for i,j in combinations(range(5),2):equality(square_distance(base[i],base[j])==K.chord(5,j-i))
    points={};panel=base
    for row in rows:
        for v,p in zip(row,panel):
            if v in points:equality(points[v]==p)
            points[v]=p
        panel=[step(p) for p in panel]
    equality(panel==base)
    outer=[v for r in rows for v in (r[4],r[3])]; inner_labels=[r[1] for r in rows]
    for label in (outer,inner_labels):
        for i,j in combinations(range(len(label)),2):
            equality(square_distance(points[label[i]],points[label[j]])==K.chord(len(label),j-i))
    # Check both triangular bridges at every contact using the same labeling.
    for row,nxt in zip(rows,rows[1:]+rows[:1]):
        equality(square_distance(points[row[1]],points[nxt[1]])==K.one)
        equality(square_distance(points[row[3]],points[nxt[4]])==K.one)
    return K,points,square_distance,outer,inner_labels


def reference_metric(pose):
    m=pose['coordinate_model'];mod=fmpq_poly([fmpq(x) for x in m['field_polynomial']]);convert=lambda cs:fmpq_poly([fmpq(x) for x in cs])%mod
    def inv(x):
        g,s,_=x.xgcd(mod)
        if g!=1:raise ArithmeticError('Singular reference frame')
        return s%mod
    ih=inv(convert(m['height_squared_coefficients']));idet=inv(convert(m['frame_determinant_coefficients']))
    p={int(v):[convert(cs) for cs in row] for v,row in m['coordinate_numerators'].items()}
    def chord(i,j):
        x,y,z=sub(p[i],p[j]);return (x*x+ih*y*y+ih*idet*z*z)%mod
    return chord,mod


def compare(faces,pose):
    require_reference(faces,pose)
    ref,mod=reference_metric(pose);results=[]; start=monotonic()
    for ring in rings(faces):
        rows=ring['vertices'];positive=None
        for sign in (-1,1):
            K,pts,chord,outer,inner=construction(rows,sign);phi=K.one+K.u[5]
            index=next(i for i in range(1,phi.degree()+1) if phi[i]);q_ref=ref(inner[0],inner[2]);phi_ref=(q_ref-1)%mod
            if (phi_ref**2-phi_ref-1)%mod:raise ArithmeticError('Reference inner-ring diagonal is not golden')
            pair=[list(map(arb,pose['coordinate_balls'][str(i)])) for i in (inner[0],inner[2])]
            if not sum(x*x for x in sub(*pair))>1:
                raise ArithmeticError('The real reference diagonal does not select the positive golden ratio')
            pairs=0
            for i,j in combinations(pts,2):
                value=chord(pts[i],pts[j]);beta=value[index]/phi[index];alpha=value[0]-beta*phi[0]
                if value!=alpha+beta*phi:raise ArithmeticError('Unexpected coefficient outside Q(sqrt(5))')
                if (alpha+beta*phi_ref-ref(i,j))%mod:raise ArithmeticError(f'Reference distance mismatch {sign=} {i=} {j=}')
                pairs+=1
            if positive is None:positive=pts
            else:
                for v,p in pts.items():
                    if positive[v] != [p[0],p[1],-p[2]]:raise ArithmeticError('Uniform signs are not mirror-congruent')
            results.append(dict(panels=ring['panels'],joint_parameter=sign,vertices=len(pts),
                inner_cycle=inner,outer_cycle=outer,all_55_boundary_chord_identities=True,
                outer_chord_count=45,inner_chord_count=10,triangular_bridges_checked=10,
                reference_labeled_pair_distances_equal=pairs,
                exact_arithmetic='Q(2cos(pi/10)); compare distances through Q(phi) in the isolated reference degree-eight field'))
    return dict(uniform_rings=results,opposite_signs_are_mirror_congruent=True,
                seconds=monotonic()-start,scope='Only the two uniform joint words; no global completeness inference')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('input',type=Path);p.add_argument('pose',type=Path);p.add_argument('out',type=Path)
    args=p.parse_args();d=compare(json.loads(args.input.read_text())['faces'],json.loads(args.pose.read_text()));args.out.write_text(json.dumps(d,indent=2)+'\n');print(d['seconds'],[(r['panels'],r['joint_parameter'],r['reference_labeled_pair_distances_equal']) for r in d['uniform_rings']])
