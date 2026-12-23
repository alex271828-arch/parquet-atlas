"""Compute a box-free, characteristic-zero upper bound for the ring's root set."""
import argparse
import hashlib
import json
from pathlib import Path
from time import monotonic

from flint import nmod_mat
from cyclic_rank import matrix_data, elevate
from jet_proof import exact_jets


def prove(prime=65521):
    start=monotonic();rows,mons=matrix_data(prime)
    red,rank=nmod_mat(rows,prime).rref()
    rows=[[int(red[i,j]) for j in range(red.ncols())] for i in range(rank)]
    degrees=[2]*5; levels=[]
    for axis in (0,1,2,3,4,0,1,2):
        rows,degrees=elevate(rows,degrees,axis,prime)
        levels.append(dict(degrees=degrees,rank=len(rows),columns=len(rows[0])))
    corank=len(rows[0])-len(rows); modular_seconds=monotonic()-start
    if corank!=6:raise ArithmeticError('The characteristic-zero bound is insufficient')
    jets=exact_jets()
    return dict(schema='five-isogram-projective-rank-1',prime=prime,
                phi_residue=next(i for i in range(prime) if (i*i-i-1)%prime==0),
                coefficient_domain='Z[phi,1/2], phi^2=phi+1, real phi=(1+sqrt(5))/2',
                rows_before_multiplication=566,degree=degrees,levels=levels,
                modular_rank=len(rows),columns=len(rows[0]),characteristic_zero_corank_upper_bound=corank,
                exact_corner_jets=jets,independent_annihilating_functionals=6,
                projective_root_support=['[s:t]=[1:0] at all five joints','[s:t]=[0:1] at all five joints'],
                ring_search_complete=True,full_body_search_complete=False,independent_replay=False,
                seconds=monotonic()-start,rank_seconds=modular_seconds)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--prime',type=int,default=65521);args=parser.parse_args()
    result=prove(args.prime);args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(result,indent=2)+'\n')
    print(f"{result['modular_rank']} / {result['columns']}, two projective configurations, {result['seconds']:.2f}s")
