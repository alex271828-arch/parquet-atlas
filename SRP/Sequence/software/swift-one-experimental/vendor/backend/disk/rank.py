"""An optional local rank witness: a rigorous nonzero Jacobian on one real sheet of the two expressions."""
from fractions import Fraction
from flint import arb,ctx
import random

def witness(system,tries=80):
    model=system['reconstruction'];pair=system['selected_closures']['conditions']
    ends=[row['comparison_gates'] for row in pair];needed=set()
    heights={h['node']:h for h in model['heights']}
    nodes=model['nodes'];needed.update(k for edge in ends for k in edge)
    for k in range(max(needed),-1,-1):
        if k not in needed:continue
        tag,*args=nodes[k]
        if k in heights:needed.add(heights[k]['radicand'])
        elif tag in ('+','-','*','/'):needed.update(args)
    order=sorted(needed);rng=random.Random(7361)
    with ctx.workprec(128):
        constants={f'corner_{n}':1/(arb.pi()/int(n)).tan() for n in model['corner_constants']}
        for _ in range(tries):
            ts=[Fraction(rng.randrange(-63,64),64) for _ in range(2)]
            charts=[rng.choice((1,-1)),rng.choice((1,-1))]
            cs=[];ss=[]
            for x,c in zip(ts,charts):
                t=arb(x.numerator)/x.denominator;d=1+t*t
                cs.append(c*(1-t*t)/d);ss.append(2*t/d)
            Z={};signs={}
            for k in order:
                tag,*args=nodes[k];z=arb(0)
                if k in heights:
                    v,a,b=Z[heights[k]['radicand']]
                    if not v>0:break
                    s=rng.choice((1,-1));signs[k]=s;u=s*v.sqrt()
                    value=(u,a/(2*u),b/(2*u))
                elif tag=='int':value=(arb(args[0]),z,z)
                elif tag=='var':value=(constants[args[0]],z,z)
                elif tag in ('seedcos','seedsin'):
                    axis=args[0];x=cs[axis] if tag=='seedcos' else ss[axis]
                    derivative=-ss[axis] if tag=='seedcos' else cs[axis]
                    value=(x,derivative if axis==0 else z,derivative if axis==1 else z)
                else:
                    u,ua,ub=Z[args[0]];v,va,vb=Z[args[1]]
                    if tag=='+':value=(u+v,ua+va,ub+vb)
                    elif tag=='-':value=(u-v,ua-va,ub-vb)
                    elif tag=='*':value=(u*v,ua*v+u*va,ub*v+u*vb)
                    elif tag=='/':
                        if v.contains(0):break
                        x=u/v;value=(x,(ua-x*va)/v,(ub-x*vb)/v)
                    else:raise ValueError('Unknown closure gate '+tag)
                Z[k]=value
            else:
                F=[[x-y for x,y in zip(Z[i],Z[j])] for i,j in ends]
                det=F[0][1]*F[1][2]-F[1][1]*F[0][2]
                if not det.contains(0):
                    return dict(scope='Nonzero Jacobian on one regular real branch of the selected expressions; this point need not close and says nothing about other branches.',
                                compact=list(map(str,ts)),cosine_chart=charts,signed_height_nodes=signs,
                                residuals=[str(f[0]) for f in F],determinant=str(det))
    return None
