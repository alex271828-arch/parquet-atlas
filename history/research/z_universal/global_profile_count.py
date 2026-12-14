"""Count all vertex-star profiles before fold filtering without listing profiles."""
from argparse import ArgumentParser
from collections import Counter
from itertools import islice
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic

from face_budgets import inventories, vertex_stars


def census(fixed=None, measure=0):
    started=monotonic()
    source=Path(__file__).with_suffix('.cpp')
    stars=vertex_stars()
    inputs=[(s.pentagons,s.defect_units,s.angles.count(60)-s.obtuse,s.right,s.obtuse) for s in stars]
    with TemporaryDirectory() as d:
        exe=Path(d)/'profiles'
        subprocess.run(['c++','-std=c++17','-O3',source,'-o',exe],check=True)
        data=''.join(' '.join(map(str,s))+'\n' for s in inputs)
        if fixed:
            t,r,u,p=fixed
            n=int(subprocess.check_output([exe,*map(str,fixed)],text=True,input=data))
            result=dict(triangles=t,rectangles=r,oblique_quadrilaterals=u,pentagons=p,profiles=n)
            if measure:
                from collars import CollarTable
                from star_partition import iter_star_profiles
                tab=CollarTable(dict(T=t,R=r,Z=u,P=p))
                _,profiles=iter_star_profiles(tab)
                t0=monotonic();count=sum(1 for _ in islice(profiles,measure))
                seconds=monotonic()-t0
                result.update(observed=count,observed_seconds=seconds,rate=count/seconds)
            return result
        rows=subprocess.check_output([exe],text=True,input=data)
        ordinary=int(subprocess.check_output([exe,'--ordinary'],text=True,input=data))
    counts={int(p):(int(n),int(g)) for p,n,g in map(str.split,rows.splitlines())}
    if ordinary!=counts[0][0]:
        raise RuntimeError('independent pentagon-free traversal disagrees')
    budgets=Counter();groups=Counter()
    for v,(t,r,a,z,p) in inventories():
        budgets[p]+=1
        if z==2:groups[p]+=1
    return dict(face_inventories=sum(budgets.values()),distinct_cyclic_stars=len(stars),
                profiles_across_face_inventories=sum(n for n,g in counts.values()),
                pentagon_free_control=ordinary,grouped_face_inventories=sum(groups.values()),profiles_with_az_grouped=sum(g for n,g in counts.values()),
                by_p=[dict(pentagons=p,face_inventories=budgets[p],profile_occurrences=counts[p][0],
                           grouped_face_inventories=groups[p],profiles_with_az_grouped=counts[p][1])
                      for p in sorted(counts)],seconds=round(monotonic()-started,4))


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('--fixed',type=int,nargs=4,metavar=('T','R','U','P'),help='exact coefficient at these face totals')
    p.add_argument('--measure',type=int,default=0,help='enumerate up to this many profiles for the fixed inventory')
    args=p.parse_args()
    if args.measure<0 or args.measure and not args.fixed or args.fixed and (
        min(args.fixed)<0 or args.fixed[2]<2 or args.fixed[3]>12):
        p.error('invalid pass Z inventory or measurement size')
    print(json.dumps(census(args.fixed,args.measure),indent=2))
