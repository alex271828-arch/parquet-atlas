"""Lower bound implied by disjoint real torus coordinates for sign-free elimination."""
import argparse,json
from pathlib import Path
from flint import arb,ctx
from search import digest

def main(a):
    raw=a.controls.read_bytes();d=json.loads(raw);stored=[];indexes=[]
    refined=json.loads(a.refined.read_bytes()) if a.refined else None
    if refined and refined['parent_sha256']!=digest(raw):raise ValueError('Mismatched source')
    extra={r['index'] for r in refined['rows'] if r['isolation']} if refined else set()
    for row in d['rows']:
        if not any(z['isolation'] for z in row.get('branches',[])) and row['index'] not in extra:continue
        c=row['charts'];x=list(map(arb,row['compact']))
        if any(not abs(z)<1 for z in x) or x[0].contains(0) or c[1]<0 and x[1].contains(0):continue
        if x[0]<0:x=[-z for z in x]
        if any(cc==c and all(u.overlaps(v) for u,v in zip(x,y)) for cc,y in stored):continue
        stored.append((c,x));indexes.append(row['index'])
    p=json.loads(a.arm.read_bytes());disks=len(stored);arms=p['disjoint_fold_pairs_up_to_reflection']
    report=dict(scope='For two coprime sign-free plane polynomials required to vanish on all recovered fold pairs, Bezout bounds the product of total degrees below by the number of distinct projected points. It does not bound a necessary condition that can already discard them for embedding.',catalog_proof_sha256=digest(raw),arm_proof_sha256=digest(a.arm.read_bytes()),refined_sha256=digest(a.refined.read_bytes()) if a.refined else None,
        disk_distinct_up_to_reflection=disks,disk_indexes=indexes,disk_plane_degree_product_lower=2*disks,
        two_arm_distinct_up_to_reflection=arms,two_arm_plane_degree_product_lower=2*arms,
        chart_comment='Exclude both semicircle seams, exclude reflection-fixed first coordinate, then invert the negative-cosine coordinate into the ordinary projective half-angle to compare universal chart points.')
    with a.out.open('x') as f:json.dump(report,f,indent=2)
    print(disks,2*disks,arms,2*arms)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('controls',type=Path);p.add_argument('arm',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--refined',type=Path)
    with ctx.workprec(192):main(p.parse_args())
