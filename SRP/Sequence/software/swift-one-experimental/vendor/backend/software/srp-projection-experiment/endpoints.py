"""Build the full gauge-fixed polynomial metric system and track critical endpoints.

Supported exact face coefficients: regular triangles, squares, pentagons and
hexagons. Free coordinate triples use the basis of the two anchor edges and
their oriented unit normal. Both mirror poses are retained.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from time import monotonic

import sympy as s
from sympy.polys.matrices import DomainMatrix

HERE=Path(__file__).resolve().parent
sys.dont_write_bytecode=True
sys.path.insert(0,str(HERE.parent/'regular-face-staged-runner-adaptive-v7'))
from metric_forms import weights


def eliminate_chord_differences(edges, q, k, field):
    # In the quadratic part every coordinate triple shares the same weight.
    # First cancel those outer products. The remaining rows are exact linear
    # constraints, including dependencies between more than two chords.
    pairs=[(i,j) for i in range(k) for j in range(i,k)]
    rows=[]
    for entry in edges:
        a,b,c,*w=map(s.sympify,entry['offset_weight'])
        lin=[2*v*u for v in w for u in (a+q*b,b+q*a,c)]
        rhs=s.sympify(entry['length2'])-(a*a+b*b+c*c+2*q*a*b)
        rows.append([s.expand(w[i]*w[j]) for i,j in pairs]+[s.expand(z) for z in lin]+[s.expand(rhs)])
    if not rows:
        return None
    dm=DomainMatrix.from_Matrix(s.Matrix(rows)).convert_to(field)
    red,pivs=dm.rref()
    affine=[(i,p-len(pairs)) for i,p in enumerate(pivs) if p>=len(pairs)]
    if not affine:return None
    if affine[-1][1]==3*k:
        raise ValueError('Contradictory affine consequence of full chord equations')
    free=sorted(set(range(3*k))-{j for _,j in affine})
    matrix=red.to_Matrix()
    back=[[0]*(len(free)+1) for _ in range(3*k)]
    for j,k0 in enumerate(free):back[k0][j+1]=1
    for i,k0 in affine:
        back[k0]=[matrix[i,-1]]+[-matrix[i,len(pairs)+j] for j in free]
    return [list(map(str,row)) for row in back]


def build(faces, reduce_chords=True):
    if not faces or any(len(f) not in (3,4,5,6) or len(set(f))!=len(f) for f in faces):
        raise ValueError('Expected regular 3-, 4-, 5-, or 6-gons with distinct labels')
    labels=sorted(set().union(*faces))
    connected={labels[0]}
    while True:
        enlarged=connected.union(*(set(f) for f in faces if connected.intersection(f)))
        if enlarged==connected:break
        connected=enlarged
    if connected!=set(labels):
        raise ValueError('A connected incidence complex is required for the coordinate bound')
    n=len(labels);index={v:i for i,v in enumerate(labels)}
    anchor=max(faces,key=len)
    rows=[]
    edges={}
    for face in faces:
        refs=[face[0],face[1],face[-1]]
        if len(face)>3:
            coeffs=weights(face,refs)
            for vertex in face[2:-1]:
                row=[0]*(n+3)
                row[index[vertex]]=1
                for j,c in zip(refs,coeffs[vertex]):
                    row[index[j]]=-c
                rows.append(row)
        for i,j,length in [(0,1,1),(0,2,1),(1,2,2+2*s.cos(2*s.pi/len(face)))]:
            key=tuple(sorted((index[refs[i]],index[refs[j]])))
            if key in edges and s.simplify(edges[key]-length)!=0:
                raise ValueError('Conflicting chord lengths')
            edges[key]=length
    for v,xyz in zip([anchor[0],anchor[1],anchor[-1]],[(0,0,0),(1,0,0),(0,1,0)]):
        row=[0]*n+list(xyz)
        row[index[v]]=1
        rows.append(row)
    field=s.QQ.algebraic_field(s.sqrt(5))
    matrix=DomainMatrix.from_Matrix(s.Matrix(rows)).convert_to(field)
    reduced,pivots=matrix.rref()
    if any(p>=n for p in pivots):
        raise ValueError('Face affine identities conflict with anchor gauge')
    R=reduced.to_Matrix()
    free=sorted(set(range(n))-set(pivots))
    coordinates=[[0]*(len(free)+3) for _ in labels]
    for j,i in enumerate(free):
        coordinates[i][j+3]=1
    for i,piv in enumerate(pivots):
        coordinates[piv]=list(R[i,n:])+[-R[i,j] for j in free]
    constraints=[]
    q=-s.cos(2*s.pi/len(anchor))
    for (i,j),length in sorted(edges.items()):
        row=[s.expand(a-b) for a,b in zip(coordinates[i],coordinates[j])]
        if not any(row[3:]):
            a,b,c=row[:3]
            if s.simplify(a*a+b*b+c*c+2*q*a*b-length)!=0:
                raise ValueError('Inconsistent fixed metric')
            continue
        constraints.append(dict(pair=[labels[i],labels[j]],offset_weight=list(map(str,row)),length2=str(length)))
    transform=eliminate_chord_differences(constraints,q,len(free),field) if reduce_chords else None
    dimension=3*len(free) if transform is None else len(transform[0])-1
    return dict(labels=labels,faces=faces,anchor=anchor,free_labels=[labels[i] for i in free],
                basis_dot=str(q),vertex_rows=[list(map(str,row)) for row in coordinates],
                constraints=constraints,affine_gauge_dimension=3*len(free),coordinate_map=transform,
                n=dimension,prescribed_starts=str(3**dimension))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path);p.add_argument('out',type=Path)
    p.add_argument('--paths',type=int,default=27)
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--offset',type=int,default=0)
    p.add_argument('--unreduced',action='store_true',help='Skip chord-difference elimination')
    a=p.parse_args()
    if a.paths<0 or a.workers<1 or a.offset<0:p.error('Invalid path range or workers')
    start=monotonic();a.out.mkdir(exist_ok=False,parents=True)
    data=json.loads(a.input.read_text())
    model=build(data['faces'],not a.unreduced)
    model.update(input_sha256=hashlib.sha256(a.input.read_bytes()).hexdigest())
    path=a.out/'model.json';path.write_text(json.dumps(model,indent=2))
    built=monotonic()
    if a.paths and model['n']:
        project=HERE.parent/'c35-hauenstein-search-20261031'
        subprocess.run(['julia','--startup-file=no',f'--project={project}',f'--threads={a.workers}',
                        str(HERE/'track.jl'),str(path),str(a.out),str(a.paths),str(a.offset)],check=True)
    (a.out/'timing.json').write_text(json.dumps(dict(seconds=monotonic()-start,model_seconds=built-start,
                                                     workers=a.workers)))


if __name__=='__main__':
    main()
