"""Projective joint coordinates for a cyclic ring of regular pentagons.

Export full characteristic-zero closure equations, or run a modular complexity
probe. A modular answer is diagnostic only. The ring is a necessary fragment.
"""
import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path
from time import monotonic

HERE = Path(__file__).resolve().parent
OUTPUTS = HERE.parents[1]
sys.dont_write_bytecode = True
sys.path.append(str(OUTPUTS/'srp-realizations-v0.1'))
from exact_model import get_field
from fractions import Fraction


def rings(faces):
    """Return ordered faces [left joint, inner, right joint, outer, outer]."""
    pent = {i:f for i,f in enumerate(faces) if len(f)==5}
    edges = {frozenset(f) for f in faces if len(f)==3}
    adj = {i:[j for j,g in pent.items() if j!=i and len(set(f)&set(g))==1] for i,f in pent.items()}
    result=[]; seen=set()
    for start in pent:
        if start in seen or len(adj[start])!=2: continue
        cycle=[start, min(adj[start])]
        while len(adj[cycle[-1]])==2:
            nxt=next(k for k in adj[cycle[-1]] if k!=cycle[-2])
            if nxt in cycle: break
            cycle.append(nxt)
        if len(cycle)!=5 or start not in adj[cycle[-1]]: continue
        seen.update(cycle); rows=[]
        for i,vertex in enumerate(cycle):
            f=pent[vertex]; left,=set(f)&set(pent[cycle[i-1]])
            right,=set(f)&set(pent[cycle[(i+1)%5]])
            row=next(([f[(f.index(left)+s*j)%5] for j in range(5)] for s in (1,-1)
                      if f[(f.index(left)+s*2)%5]==right),None)
            if row is None:break
            rows.append(row)
        if len(rows)==5 and all(frozenset([r[2],r[1],n[1]]) in edges and
                                frozenset([r[2],r[3],n[4]]) in edges
                                for r,n in zip(rows,rows[1:]+rows[:1])):
            result.append(dict(panels=cycle,vertices=rows))
    return result


def qm(a,b):
    w,x,y,z=a; W,X,Y,Z=b
    return (w*W-x*X-y*Y-z*Z, w*X+x*W+y*Z-z*Y,
            w*Y+y*W+z*X-x*Z, w*Z+z*W+x*Y-y*X)


def evaluate(ts):
    import math
    phi=(1+math.sqrt(5))/2; a=(0,-(phi-1)/2,math.cos(math.pi/10),0); b=(0,0,0,phi/2)
    p,d=a,b
    for t in ts:
        r=(1+t*t,0,2*phi*t,(1-t*t)/math.sqrt(3))
        u,v=qm(p,r),qm(d,r)
        p=qm(u,a);d=tuple(x+y for x,y in zip(qm(v,a),qm(u,b)))
    return p,d


def field_code(prime):
    f=get_field((5,12,20)); desc=f.descriptor()
    def expr(poly):
        return '('+'+'.join(f'({c})*a^{i}' for i,c in enumerate(poly) if Fraction(c))+')' if any(map(Fraction,poly)) else '0'
    if prime:
        def val(coeff,t):
            r=0
            for c in reversed(coeff):
                q=Fraction(c);r=(r*t+q.numerator*pow(q.denominator,-1,prime))%prime
            return r
        root=next((i for i in range(prime) if val(desc['polynomial'],i)==0),None)
        if root is None:raise ValueError('Choose a prime splitting the coefficient field')
        ring=str(prime); minpoly=''; conv=lambda poly:str(val(f.serial(poly),root))
    else:
        ring='(0,a)';minpoly='minpoly='+expr(desc['polynomial'])+';';conv=lambda poly:expr(f.serial(poly))
    return ring,minpoly,conv(f.one+f.u[5]),conv(f.u[20]),conv(f.u[12]),desc


def singular_source(prime=0, saturation=False, analysis=False):
    domain,minpoly,phi,twocos,sqrt3,desc=field_code(prime)
    code=f'''ring RR={domain},(t1,t2,t3,t4),dp;
{minpoly}
number two=2; number phi={phi}; number co=({twocos})/two; number rt={sqrt3};
proc qm(matrix A,matrix B) {{
matrix C[4][1];
C[1,1]=A[1,1]*B[1,1]-A[2,1]*B[2,1]-A[3,1]*B[3,1]-A[4,1]*B[4,1];
C[2,1]=A[1,1]*B[2,1]+A[2,1]*B[1,1]+A[3,1]*B[4,1]-A[4,1]*B[3,1];
C[3,1]=A[1,1]*B[3,1]+A[3,1]*B[1,1]+A[4,1]*B[2,1]-A[2,1]*B[4,1];
C[4,1]=A[1,1]*B[4,1]+A[4,1]*B[1,1]+A[2,1]*B[3,1]-A[3,1]*B[2,1];
return(C); }}
matrix G[4][1]=0,-(phi-1)/2,co,0; matrix K[4][1]=0,0,0,phi/2;
matrix P=G; matrix D=K; matrix U,V,H; poly t; poly den=1;
for (int j=1;j<=4;j++) {{ t=var(j); H=matrix(ideal(1+t^2,0,2*phi*t,(1-t^2)/rt),4,1);
den=den*(H[1,1]^2+H[3,1]^2+H[4,1]^2);
U=qm(P,H); V=qm(D,H); P=qm(U,G); D=qm(V,G)+qm(U,K); }}
ideal I=D[2,1],D[3,1],D[4,1],P[2,1],D[1,1],P[1,1]^2-(2-phi)*P[3,1]^2-3*P[4,1]^2;
ideal ctrl=I; for (int k=1;k<=4;k++) {{ctrl=subst(ctrl,var(k),-1);}}
if(size(simplify(ctrl,2))!=0) {{print("CONTROL_FAILURE");quit;}}
write(":w closure.txt",string(I));
print("CLOSURE_WRITTEN");
'''
    if analysis:
        code+='option(redSB); ideal J=std(I); print("RAW_DIMENSION"); print(dim(J));\n'
        if saturation:
            code+='LIB "elim.lib"; J=sat(J,ideal(den*P[1,1]))[1]; J=std(J);\n'
        code+='print("DIMENSION"); print(dim(J)); print("QUOTIENT_DEGREE"); print(vdim(J)); write(":w basis.txt",string(J)); print("BASIS_FINISHED");\n'
    return code+'quit;\n',desc


def singular():
    return shutil.which('Singular') or next((str(p) for p in Path('/Applications').glob('SageMath*.app/Contents/Frameworks/Sage.framework/Versions/*/local/bin/Singular') if p.is_file()),None)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=OUTPUTS/'regular-face-enumerator-v9/runs/C41/input.json')
    parser.add_argument('--out',type=Path,required=True);parser.add_argument('--prime',type=int,default=0)
    parser.add_argument('--basis',action='store_true');parser.add_argument('--saturate',action='store_true');parser.add_argument('--seconds',type=float,default=0)
    args=parser.parse_args(); out=args.out.resolve();out.mkdir(parents=True,exist_ok=False)
    faces=json.loads(args.input.read_text())['faces']; cycles=rings(faces)
    if not cycles:raise ValueError('No supported five-pentagon ring found')
    source,field=singular_source(args.prime,args.saturate,args.basis);(out/'closure.sing').write_text(source)
    began=monotonic();status='exported'; exe=singular()
    if exe:
        try:
            with (out/'singular.log').open('w') as log:
                p=subprocess.run([exe,'-q','closure.sing'],cwd=out,stdout=log,stderr=subprocess.STDOUT,timeout=args.seconds or None)
            log=(out/'singular.log').read_text(); status='computed' if p.returncode==0 and 'CLOSURE_WRITTEN' in log and not any(line.lstrip().startswith('?') for line in log.splitlines()) else 'engine_error'
        except subprocess.TimeoutExpired: status='unfinished_basis'
    data=dict(status=status,seconds=monotonic()-began,prime=args.prime,field=field,rings=cycles,unknowns=4,
              equations=6,coverage='necessary for every admissible C41 body; reconstruct and filter all remaining faces',global_search_complete=False)
    (out/'result.json').write_text(json.dumps(data,indent=2)+'\n');print(status,len(cycles),data['seconds'])
    return 1 if status=='engine_error' else 0


if __name__=='__main__':raise SystemExit(main())
