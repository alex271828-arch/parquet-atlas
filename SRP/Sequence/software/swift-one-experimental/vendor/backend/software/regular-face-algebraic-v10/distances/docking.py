"""Exact belt incidence and exposure bounds for two rigid regular boundary cycles.

The geometric proof is in DOCKING.md. This program checks its combinatorial
hypothesis and constructs rigorous enclosures of its trigonometric constants.
It does not claim to prove that the boundary cycles must be regular.
"""
import argparse
import json
from pathlib import Path
from flint import arb, ctx

HERE=Path(__file__).resolve().parent
A_C41=[8,9,10,11,18,19,21,22,14,15]
B_C41={16,25,17,26,27,35,28,29,23,24}


def read_belt(faces, a, b_labels):
    n=len(a)
    if n<5 or len(set(a))!=n or len(b_labels)!=n or set(a)&set(b_labels):
        raise ValueError('Expected two disjoint boundary cycles of common length at least five')
    triangles={frozenset(f):i for i,f in enumerate(faces) if len(f)==3}
    b=[]; face_ids=[]
    for j,x in enumerate(a):
        edge={x,a[(j+1)%n]}
        matches=[(v,triangles[frozenset(edge|{v})]) for v in b_labels if frozenset(edge|{v}) in triangles]
        if len(matches)!=1:
            raise ValueError(f'Expected one belt apex on boundary edge {edge}')
        v,index=matches[0];b.append(v);face_ids.append(index)
    if set(b)!=set(b_labels):raise ValueError('The second cycle is not covered exactly once')
    for j,x in enumerate(b):
        triple=frozenset((x,b[(j+1)%n],a[(j+1)%n]))
        if triple not in triangles:raise ValueError(f'Missing alternating belt triangle {triple}')
        face_ids.append(triangles[triple])
    return dict(anchor_order=a,second_order=b,triangle_indices=face_ids)


def dock_constants(n):
    if n<5: raise ValueError('The Fourier rigidity argument needs at least five directions')
    delta=arb.pi()/n
    radius=1/(2*delta.sin())
    incircle=radius*delta.cos()
    h2=1-(2*radius*(delta/2).sin())**2
    opposite_h2=1-(2*radius*(delta/2).cos())**2
    if not (h2>0 and opposite_h2<0):raise ArithmeticError('Docking branch sign undecided')
    return radius,incircle,h2.sqrt(),opposite_h2


def c41_bounds():
    radius,incircle,height,negative=dock_constants(10)
    phi=(1+arb(5).sqrt())/2
    rho_i=1/(2*(arb.pi()/5).sin())
    rho_j=phi*rho_i
    z_j=(arb(3)/4-(incircle-rho_j)**2).sqrt()
    max_i_above_j=(1-phi**2/4).sqrt()
    polar_lift=(1-rho_i*rho_i).sqrt()
    # The antiprism hull contains at each level the disk common to its two
    # regular ends, by taking convex combinations of their same xy point.
    margins=dict(contact_radius_inside_both_inscribed_disks=incircle-rho_j,
                 contact_height_above_rim=z_j,contact_below_other_rim=height-z_j,
                 opposite_contact_azimuth_impossible=incircle+rho_j-1,
                 outward_inner_ring_stays_outside_belt=z_j-max_i_above_j,
                 wrong_pole_stays_below_other_rim=height-polar_lift)
    if any(not x>0 for x in margins.values()): raise ArithmeticError('Exposure bound undecided')
    return dict(radius=str(radius),incircle=str(incircle),belt_height=str(height),
                opposite_phase_height_squared=str(negative),contact_radius=str(rho_j),
                inner_radius=str(rho_i),contact_height=str(z_j),polar_lift=str(polar_lift),
                margins={k:str(x) for k,x in margins.items()})


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=HERE.parents[1]/'regular-face-enumerator-v9/runs/C41/input.json')
    parser.add_argument('--out',type=Path,default=HERE/'C41-docking.json')
    args=parser.parse_args();faces=json.loads(args.input.read_text())['faces']
    with ctx.workprec(256):
        report=dict(case='C41',hypothesis='cap rings certified congruent to outward regular-decagon witness up to reflection',
                    belt=read_belt(faces,A_C41,B_C41),geometry=c41_bounds(),
                    docking_count_with_first_rim_fixed=2,
                    admissible_count_conditional_on_cap_hypothesis=1,
                    independent_replay=False)
        # Control uses a different size and arbitrary label naming.
        n=5;a=[f'a{j}' for j in range(n)];b=[f'b{j}' for j in range(n)]
        controlfaces=[[a[j],a[(j+1)%n],b[j]] for j in range(n)]+[[b[j],b[(j+1)%n],a[(j+1)%n]] for j in range(n)]
        report['pentagonal_antiprism_control']=dict(belt=read_belt(controlfaces,a,set(b)),height=str(dock_constants(n)[2]))
        args.out.write_text(json.dumps(report,indent=2)+'\n')
        print('C41 alternating belt:',report['belt']['second_order'],'certified height',report['geometry']['belt_height'])
        print('inward contact excluded with height margin',report['geometry']['margins']['contact_below_other_rim'])

if __name__=='__main__':main()
